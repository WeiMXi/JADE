/// Select the compiled ROOT before the dynamic loader opens the native backend.
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <unistd.h>
#ifndef STDOSC_BACKEND_NAME
#define STDOSC_BACKEND_NAME "StandardOscScanMPI.native"
#endif
int main(int argc,char**argv){
    const auto executable=std::filesystem::canonical("/proc/self/exe");
    const auto backend=executable.parent_path()/STDOSC_BACKEND_NAME;
    std::string libraries=STDOSC_ROOT_LIBDIR;
    if(std::string(STDOSC_COMPILER_LIB).size())libraries+=":" STDOSC_COMPILER_LIB;
    if(const char* old=std::getenv("LD_LIBRARY_PATH")){
        std::istringstream parts(old);std::string item;
        while(std::getline(parts,item,':')){
            if(item.empty())continue;
            // Remove only competing ROOT library directories, retaining Intel/MPI runtimes.
            std::error_code error;
            if(item!=STDOSC_ROOT_LIBDIR && std::filesystem::exists(std::filesystem::path(item)/"libCore.so",error))continue;
            libraries+=':'+item;
        }
    }
    setenv("LD_LIBRARY_PATH",libraries.c_str(),1);
    setenv("ROOTSYS",STDOSC_ROOT_PREFIX,1);
    unsetenv("ROOT_INCLUDE_PATH");
    std::vector<char*> args;args.push_back(const_cast<char*>(backend.c_str()));
    for(int i=1;i<argc;++i)args.push_back(argv[i]);
    args.push_back(nullptr);
    execv(backend.c_str(),args.data());
    std::cerr<<"Cannot execute native backend "<<backend<<'\n';return 127;
}
