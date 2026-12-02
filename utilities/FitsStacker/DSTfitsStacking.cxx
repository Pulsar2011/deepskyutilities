/**
 * @file DSTastrometry.cxx
 * @brief Implementation of DST::astrometry::solver.
 * @author GILLARD William — Centre de Physique des Particules de Marseille
 *
 * @copyright Licensed under PolyForm Noncommercial 1.0.0.
 * You may use, share and adapt this code for noncommercial purposes.
 * Commercial use requires a separate licence from the author.
 * Full licence text: https://polyformproject.org/licenses/noncommercial/1.0.0/
 **/

#include <limits>

#include <DSTCore/OptionManager.h>
#include <DSTCore/DSS_version.h>
#include <DSTools/DST_version.h>
#include <DSTdisplay/DSD_version.h>
#include <DSTfits/DSF_version.h>
#include <DSTfits/FITSmanager.h>
#include <DSTfits/FITSimg.h>
#include <DSTfits/FITShdu.h>
#include <DSTfits/FITSnumeric.h>
#include <DSTmath/DSTmath.h>
#include <DSTools/DSTimageStacking.h>


#include <functional>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <future> // added for std::async
#include <vector>
#include <utility>
#include <string>
#include <glob.h>
#include <filesystem>


using namespace DSL;
using namespace DST;
namespace fs = std::filesystem;

using fvector = std::vector<std::pair<std::string, std::string>>;
using StackMode = DST::stack::StackingMethod;

const std::string DSS_need = "v2.0.0";
const std::string DSD_need = "v1.2.4";
const std::string DSF_need = "v1.5.0";
const std::string ThisVersion = "v1.0.0";

class UOption : protected DOption
{
    
private:
    fvector hdu_list;
    StackMode MODE;
    float sigma_clip;
    bool useWCS = false;

    std::vector<std::string> expandWildcard(const std::string& pattern)
    {
        std::vector<std::string> out;
        glob_t g{};
        if (::glob(pattern.c_str(), GLOB_TILDE, nullptr, &g) == 0)
        {
            for (size_t i = 0; i < g.gl_pathc; ++i)
                out.emplace_back(g.gl_pathv[i]);
        }
        globfree(&g);   // safe even after GLOB_NOMATCH
        return out;
    }

    void _init()
    {
        if(isInitialized)
            return;

        std::vector<std::string> inFile = GetFiles();
        for(const std::string& f : inFile)
        {
            std::string filename = f;
            std::string hdu      = "1";
            size_t      pos      = f.find_last_of(':');
            if(pos != std::string::npos)
            {
                filename = f.substr(0,pos);
                hdu      = f.substr(pos+1);
            }

            if(filename.empty())
                throw std::invalid_argument("Invalid input file: "+f);

            if(filename.find('*') != std::string::npos)
            {
                std::vector<std::string> expandedFiles = expandWildcard(filename);

                if(expandedFiles.empty())
                    throw std::invalid_argument("No files match the wildcard pattern: "+filename);

                for(std::vector<std::string>::const_iterator it = expandedFiles.cbegin(); it != expandedFiles.cend(); ++it)
                {
                    hdu_list.push_back(std::make_pair(*it,hdu));
                    std::cout<<"   \033[34m• Add input file \033[0m"<<it->c_str()<<" \033[34mwith HDU \033[0m"<<hdu.c_str()<<std::endl;
                }
                continue;
            }

            if(!fs::exists(filename))
                throw std::invalid_argument("Input file does not exist: "+filename);

            hdu_list.push_back(std::make_pair(filename,hdu));
            std::cout<<"   \033[34m• Add input file \033[0m"<<filename.c_str()<<" \033[34mwith HDU \033[0m"<<hdu.c_str()<<std::endl;
        }

        isInitialized = true;
    }

    bool isInitialized;

public:
    UOption():DOption(),hdu_list(),MODE(StackMode::MEAN),sigma_clip(std::numeric_limits<float>::max()),useWCS(false),isInitialized(false)
    {
        AddDescription("Open a list of file and stack them into a single FITS file. The output file will contains new HDU with name 'STCK.MODE' where MODE is the stacking mode used it will also include the variance map 'STCK.VAR' and the number of frames used for each pixel 'STCK.NFRM'.");

        AddParam("filename:hdu","FITS file URL and name followed by the HDU number or HDU ExtName. When no HDU number is given, it is assumend that the primary HDU will be used. HDU numbering start at 1 for the PRIMARY HDU.");

        AddOption("--mode/-m",DParam::fparameter::string ,"The stacking mode to use. Available modes are: SUM (for the sum of pixels), AVG (for the average of pixels), MED (for the median of pixels), MIN (for the minimum of pixels), MAX (for the maximum of pixels). Default is AVG.");
        AddOption("--sigma/-s",DParam::fparameter::floatpoint ,"The sigma clipping value to use. Default is no clipping.");
        AddOption("--wcs/-w",DParam::fparameter::none ,"Use the WCS information to align the images before stacking. Default is false.");

        DOption::prg_name += "FitsStacker -- "+ThisVersion;

        if(DSS::gGIT::version() < DSS_need)
            throw std::runtime_error("[ERROR] UOption::UOption: Incompatible DSS version, please update your DSS installation to "+DSS_need+" at minimum.");
        if(DSD::gGIT::version() < DSD_need)
            throw std::runtime_error("[ERROR] UOption::UOption: Incompatible DSD version, please update your DSD installation to "+DSS_need+" at minimum.");
        if(DSF::gGIT::version() < DSF_need)
            throw std::runtime_error("[ERROR] UOption::UOption: Incompatible DSF version, please update your DSF installation to "+DSF_need+" at minimum.");
    }


    virtual ~UOption(){};
    
    bool UserParameters(std::vector<std::string>::const_iterator& it, const std::vector<std::string>& arg)
    {
        if(it == arg.end())
            return false;

        std::string param = *it;
        if(param == "--mode" || param == "-m")
        {
            ++it;
            if(it == arg.end())
                throw std::invalid_argument("Missing value for option --mode/-m");
            std::string mode = *it;
            std::transform(mode.begin(), mode.end(), mode.begin(), ::toupper);
            if(mode == "SUM")
                MODE = StackMode::SUM;
            else if(mode == "AVG" || mode == "MEAN")
                MODE = StackMode::MEAN;
            else if(mode == "MED")
                MODE = StackMode::MEDIAN;
            else if(mode == "MIN")
                MODE = StackMode::MIN;
            else if(mode == "MAX")
                MODE = StackMode::MAX;
            else
                throw std::invalid_argument("Invalid value for option --mode/-m: "+mode);
        }
        else if(param == "--sigma" || param == "-s")
        {
            ++it;
            if(it == arg.end())
                throw std::invalid_argument("Missing value for option --sigma/-s");
            sigma_clip = std::stof(*it);
        }
        else if(param == "--wcs" || param == "-w")
        {
            useWCS = true;
        }

        return true;
    }

    const bool readParameters  (int argc, char** argv)   { return InitParameters(argc, argv); _init();}
    const fvector& getFilesList() { _init(); return hdu_list;}

    const stack::StackingMethod method() const { return MODE; }
    const double getSigmaClip() const { return sigma_clip; }
    const bool useWCSinfo() const { return useWCS; }

    std::string output() const { return GetOutput(); }
};

int main(int argc, char **argv)
{
    try
    {
        UOption fOPT;
        if(!fOPT.readParameters(argc, argv))
            return EXIT_FAILURE;

        fvector hdu_list = fOPT.getFilesList();
        std::shared_ptr<FITScube> outCube = nullptr;

        std::shared_ptr<stack> stck;

        for(fvector::const_iterator it = hdu_list.cbegin(); it != hdu_list.cend(); ++it)
        {
            if(!fs::exists(it->first))
                throw std::invalid_argument("Input file does not exist: "+it->first);

            FITSmanager IN = FITSmanager(it->first,true);
            std::shared_ptr<FITScube> tmpImg = nullptr;

            try
            {
                if(it->second.find_first_not_of("0123456789") == std::string::npos)
                {
                    size_t hdu_index = static_cast<size_t>(std::stoul(it->second));
                    tmpImg = IN.GetImageAtIndex(hdu_index);
                }
                else
                {
                    tmpImg = IN.GetImage(it->second);
                }
            }
            catch(FITSexception& e)
            {
                std::cerr<<e.what()<<std::endl;
                continue;
            }
            catch(std::exception& e)
            {
                std::cerr<<e.what()<<std::endl;
                continue;
            }
            catch(...)
            {
                throw;
            }
            
            if(!tmpImg)
                throw std::runtime_error("Failed to load image from file: "+it->first+" HDU: "+it->second);

            if(!stck)
            {
                stck = std::make_shared<stack>(tmpImg,fOPT.method());
                // Allocate the whole cube once (instead of growing it at every frame) and
                // only resample through the WCS when the user asked for it (--wcs).
                stck->reserve(hdu_list.size());
                stck->setUseWCS(fOPT.useWCSinfo());
            }
            else
            {
                stck->push_back(tmpImg);
            }
            
            IN.Close();
        }

        if(!stck)
            throw std::runtime_error("No valid images were loaded for stacking.");

        if(fOPT.getSigmaClip() < std::numeric_limits<float>::max())
        {
            stck->setSigmaClip(fOPT.getSigmaClip());
        }

        stck->switchMethod( fOPT.method());
        std::shared_ptr<FITScube> result = stck->combine();
        result->SetName("STCK."+stack::methodShortName(stck->method()));

        stck->switchMethod( stack::StackingMethod::VAR );
        std::shared_ptr<FITScube> var = stck->combine();
        var->SetName("STCK."+stack::methodShortName(stack::StackingMethod::VAR));

        if(!fOPT.output().empty())
        {
            FITSmanager OUT = FITSmanager::Create(fOPT.output(),true);
            OUT.AppendKeyToPrimary("COMMENT",FITSkeyword("Stacked image created by DST::FitsStacker","",DSL::key_type::fChar));
            OUT.AppendKeyToPrimary("SOFTVER",FITSkeyword(ThisVersion,"Version of the software used to create this file",key_type::fChar));
            OUT.AppendKeyToPrimary("LIBVER",FITSkeyword(DST::gGIT::version(),"Version of the DSTools library used to create this file",key_type::fChar));
            OUT.AppendKeyToPrimary("NINPUT",FITSkeyword(std::to_string(hdu_list.size()),"Number of input images used to create this file",key_type::fUShort));
            OUT.AppendImage(*result);
            OUT.AppendImage(*var);
            OUT.Close();
        }
        else
        {
            std::cerr << "No output file specified. Stacked image and variance map will not be saved." << std::endl;
        }
    }
    catch(const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << std::endl;
        return EXIT_FAILURE;
    }
    catch(...)
    {
        std::cerr << "Unknown error occurred." << std::endl;
        return EXIT_FAILURE;
    }
}
        

