#pragma once
#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace stdosc {
inline double difference_step(std::size_t i, double x, double factor=1.) {
    // Explicit physical-coordinate steps; pull coordinates use O(1) scaling.
    return factor*(i==0 || i==1 ? 1e-5 : (i==3 ? 1e-5 : 1e-4)*std::max(1.,std::abs(x)));
}
struct Stencil { double left, right; };
inline Stencil stencil(double x, double low, double high, double h) {
    if(!std::isfinite(h)||h<=0||x<low||x>high||low>=high)
        throw std::invalid_argument("Invalid finite-difference stencil");
    // Interior is symmetric, including near a boundary. At the boundary use a legal secant.
    if(x>low && x<high) h=std::min({h,x-low,high-x});
    return {std::max(low,x-h),std::min(high,x+h)};
}
template<class F> double derivative(F&& f,double x,double low,double high,double h) {
    const auto s=stencil(x,low,high,h);
    const double left=f(s.left),right=f(s.right);
    if(!std::isfinite(left)||!std::isfinite(right))throw std::runtime_error("Invalid derivative evaluation");
    return (right-left)/(s.right-s.left);
}
// Algebraic change of one CNP term for m -> m + delta, without
// subtracting two large penalties. Match cnp() at zero prediction.
inline long double cnp_difference(long double n,long double m,long double delta,long double extra) {
    if(n==0 && extra==0)return 2*delta;
    if(n>0 && (m<=0 || m+delta<=0)){
        const auto value=[&](long double v){if(v<=0)v=1e-12L;return (v-n)*(v-n)/(3*v*n/(v+2*n)+extra);};
        return value(m+delta)-value(m);
    }
    const long double den=(n>0?3*m*n/(m+2*n):m/2)+extra;
    const long double dd=n>0?6*n*n*delta/((m+2*n)*(m+delta+2*n)):delta/2;
    return delta*(2*(m-n)+delta)/(den+dd)-(m-n)*(m-n)/den*dd/(den+dd);
}
template<class Difference> bool armijo(double value,double next,double slope,Difference&& difference) {
    if(!std::isfinite(next)||!(slope<0))return false;
    const double target=1e-4*slope;
    // Roundoff of the full objective, including its independently rounded inputs.
    // This threshold selects a calculation, not an acceptance slack.
    const double roundoff=32*std::numeric_limits<double>::epsilon()*std::max({1.,std::abs(value),std::abs(next)});
    if(std::abs(next-value)<=roundoff)return difference()<=target;
    return next<=value+target;
}
inline constexpr std::size_t base_parameter_count=29;
inline std::vector<double> read_parameters(const std::string& path) {
    std::ifstream input(path);
    if(!input)throw std::runtime_error("Cannot open parameters: "+path);
    std::vector<double> x(base_parameter_count+1);std::vector<bool> seen(x.size(),false);
    std::string line;
    while(std::getline(input,line)) {
        line=line.substr(0,line.find('#'));
        std::istringstream row(line);row>>std::ws;if(row.eof())continue;
        int i;double value;std::string extra;
        if(!(row>>i>>value)||i<0||static_cast<std::size_t>(i)>=x.size()||seen[i]||!std::isfinite(value)||(row>>extra))
            throw std::runtime_error("Malformed/duplicate parameter row: "+line);
        seen[i]=true;x[i]=value;
    }
    if(!std::all_of(seen.begin(),seen.begin()+base_parameter_count,[](bool v){return v;}))
        throw std::runtime_error("Parameters must contain all 29 base indices");
    if(!seen.back())x.pop_back();
    else if(x.back()<=0)throw std::runtime_error("Daya Bay alpha must be positive");
    return x;
}
inline std::vector<double> read_indexed_parameters(const std::string& path,std::size_t count) {
    std::ifstream input(path);
    if(!input)throw std::runtime_error("Cannot open parameters: "+path);
    std::vector<double> x(count);
    std::vector<bool> seen(count,false);
    for(std::string line;std::getline(input,line);){
        if(const auto comment=line.find('#');comment!=std::string::npos)line.resize(comment);
        std::istringstream row(line);row>>std::ws;
        if(row.eof())continue;
        std::size_t i;double value;std::string extra;
        if(!(row>>i>>value)||i>=count||seen[i]||!std::isfinite(value)||(row>>extra))
            throw std::runtime_error("Malformed/duplicate parameter row: "+path+": "+line);
        seen[i]=true;x[i]=value;
    }
    if(input.bad()||!std::all_of(seen.begin(),seen.end(),[](bool v){return v;}))
        throw std::runtime_error("Expected all "+std::to_string(count)+" parameter indices: "+path);
    return x;
}
inline int lowest_candidate(const std::vector<double>& values) {
    int best=-1;
    for(std::size_t i=0;i<values.size();++i)
        if(std::isfinite(values[i])&&(best<0||values[i]<values[best]))best=static_cast<int>(i);
    return best;
}
} // namespace stdosc
