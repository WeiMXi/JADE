#include "SolverNumerics.h++"
#include <filesystem>
#include <iostream>
#include <limits>
#include <unistd.h>
int main(){
    try{
        auto require=[](bool ok){if(!ok)throw std::runtime_error("regression failed");};
        require(std::abs(stdosc::derivative([](double x){return x*x;},2.,0.,4.,1e-4)-4)<1e-8);
        require(std::abs(stdosc::derivative([](double x){return 3*x;},0.,0.,4.,1e-4)-3)<1e-8);
        bool failed=false;try{stdosc::derivative([](double){throw std::runtime_error("inner failure");return 0.;},1.,0.,2.,.1);}catch(...){failed=true;}require(failed);
        require(stdosc::lowest_candidate({NAN,4.,2.,3.})==2);
        require(stdosc::lowest_candidate({NAN,NAN})==-1);
        // Measured cancellation at the replay point: the summed objective
        // increased by rounding, although the per-bin change meets Armijo.
        constexpr double base=582.281874891309;
        const double next=base+1.02318e-12,slope=-3.43495e-13;
        require(next>base+1e-4*slope);
        require(stdosc::armijo(base,next,slope,[]{return -2.63639e-13L;}));
        require(!stdosc::armijo(base,base,slope,[]{return 1e-13L;}));
        require(stdosc::armijo(base,base-1e-4,slope,[]{throw std::runtime_error("unexpected stable evaluation");return 0.L;}));
        for(long double n:{0.L,25.L})for(long double extra:{0.L,2.L}){
            const auto chi=[&](long double m){const auto d=m-n;return d*d/((n>0?3*m*n/(m+2*n):m/2)+extra);};
            require(std::abs(stdosc::cnp_difference(n,7,.1L,extra)-(chi(7.1L)-chi(7)))<1e-15L);
        }
        const auto path=std::filesystem::temp_directory_path()/("stdosc-parser-regression-"+std::to_string(getpid())+".tsv");
        {std::ofstream f(path);f<<"# parameters\n";for(int i=28;i>=0;--i)f<<i<<' '<<i*.1<<'\n';}
        require(stdosc::read_parameters(path.string()).size()==29);
        {std::ofstream f(path,std::ios::app);f<<"29 1.125\n";}
        const auto free=stdosc::read_parameters(path.string());require(free.size()==30&&free.back()==1.125);
        {std::ofstream f(path,std::ios::app);f<<"0 1\n";}
        failed=false;try{stdosc::read_parameters(path.string());}catch(...){failed=true;}require(failed);
        {std::ofstream f(path);f<<"0 nan\n";}
        failed=false;try{stdosc::read_parameters(path.string());}catch(...){failed=true;}require(failed);
        std::filesystem::remove(path);
        std::cout<<"gradient, boundary, failure propagation, multistart selection, Armijo, parser passed\n";
    }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
}
