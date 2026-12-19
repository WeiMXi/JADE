#include "NativeModel.h++"
#include "DataPaths.h++"
#include "DayaBayConstraint.h++"
#include "SolverNumerics.h++"
#include "../nonlinearity/nonlinearity.h++"
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TDecompChol.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <span>
#include <numeric>
#include <sstream>
#include <stdexcept>

namespace stdosc {
namespace {
using Vec = std::vector<double>;
constexpr double pi = 3.14159265358979323846;
struct Matrix {
    std::size_t rows=0, cols=0;
    Vec a;
    Matrix() = default;
    Matrix(std::size_t r,std::size_t c):rows(r),cols(c),a(r*c,0){}
    double& operator()(std::size_t r,std::size_t c){return a[r*cols+c];}
    double operator()(std::size_t r,std::size_t c)const{return a[r*cols+c];}
    Vec multiply(const Vec& x)const {
        Vec y(rows,0);
        for(std::size_t i=0;i<rows;++i)
            y[i]=std::inner_product(a.begin()+i*cols,a.begin()+(i+1)*cols,x.begin(),0.0);
        return y;
    }
};
std::unique_ptr<TFile> open(const std::string& path){
    auto f=std::unique_ptr<TFile>(TFile::Open(path.c_str(),"READ"));
    if(!f || f->IsZombie())throw std::runtime_error("Cannot open ROOT input: "+path);
    return f;
}
Vec histogram(TFile& f,const std::string& key,Vec& edges){
    const auto* h=dynamic_cast<TH1*>(f.Get(key.c_str()));
    if(!h || h->GetDimension()!=1 || h->GetNbinsX()<1)throw std::runtime_error("Missing or empty TH1: "+key);
    if(std::string(h->GetXaxis()->GetTitle()).find("MeV")==std::string::npos)
        throw std::runtime_error("Histogram axis must declare MeV: "+key);
    if(h->GetBinContent(0)!=0 || h->GetBinContent(h->GetNbinsX()+1)!=0)
        throw std::runtime_error("Nonzero flow: "+key);
    Vec v;edges.clear();
    for(int i=1;i<=h->GetNbinsX();++i){
        const double value=h->GetBinContent(i);
        if(!std::isfinite(value)||value<0)throw std::runtime_error("Invalid histogram: "+key);
        v.push_back(value);edges.push_back(h->GetXaxis()->GetBinLowEdge(i));
    }
    edges.push_back(h->GetXaxis()->GetBinUpEdge(h->GetNbinsX()));
    for(std::size_t i=1;i<edges.size();++i)
        if(!std::isfinite(edges[i])||edges[i]<=edges[i-1])throw std::runtime_error("Invalid edges: "+key);
    return v;
}
void same_edges(const Vec& a,const Vec& b){
    if(a.size()!=b.size())throw std::runtime_error("Bin edges differ");
    for(std::size_t i=0;i<a.size();++i)if(std::abs(a[i]-b[i])>1e-10)throw std::runtime_error("Bin edges differ");
}
void integers(Vec& x){for(auto& v:x){if(std::abs(v-std::round(v))>1e-7)throw std::runtime_error("Noninteger observed count");v=std::round(v);}}
double cnp_curvature(double n,double mu,double extra=0){
    if(n>0 && mu==0)mu=1e-12;
    if(n==0 && extra==0)return 0;
    const double f=n>0?n/(mu+2*n):0;
    const double den=(n>0?3*mu*f:mu/2)+extra;
    if(den==0)return 0;
    const double first=n>0?6*f*f:.5;
    const double second=n>0?-12*n*n/std::pow(mu+2*n,3):0;
    const double r=(mu-n)/den;
    return std::max(0.0,(2-4*r*first+2*r*r*first*first)/den-r*r*second);
}
std::pair<double,double> cnp(double n,double mu,double extra=0){
    if(mu<0 || !std::isfinite(mu))throw std::runtime_error("Invalid predicted count");
    if(n>0 && mu==0)mu=1e-12;
    const double fraction=n>0?n/(mu+2*n):0;
    const double variance=n>0?3*mu*fraction:mu/2;
    const double dv=n>0?6*fraction*fraction:.5;
    const double den=variance+extra;
    if(den==0)return {0,2};
    const double r=(mu-n)/den;
    return {(mu-n)*r,2*r-r*r*dv};
}
Vec pee(const Vec& energy,double baseline,const double* x){
    const double s12=x[0],s13=x[1];
    const std::array<double,3> u{std::sqrt((1-s12)*(1-s13)),std::sqrt(s12*(1-s13)),std::sqrt(s13)};
    Vec out(energy.size());
    for(std::size_t k=0;k<energy.size();++k){
        TMatrixDSym h(3);
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)h(i,j)=-7.56e-8*x[4]*energy[k]*u[i]*u[j];
        h(1,1)+=x[2]*1e-5;h(2,2)+=x[3]*1e-3;
        const TMatrixDSymEigen eigen(h);
        const auto values=eigen.GetEigenValues();const auto vectors=eigen.GetEigenVectors();
        double re=0,im=0;
        for(int j=0;j<3;++j){
            double w=0;for(int i=0;i<3;++i)w+=u[i]*vectors(i,j);w*=w;
            const double phase=2*1.267*values[j]*baseline/(energy[k]/1000);
            re+=w*std::cos(phase);im+=w*std::sin(phase);
        }
        out[k]=re*re+im*im;
    }
    return out;
}
// Stable Gaussian bin integral, with no window-loss renormalization.
double gaussian(double lo,double hi,double mean,double sigma){
    const double a=(lo-mean)/(std::sqrt(2.0)*sigma),b=(hi-mean)/(std::sqrt(2.0)*sigma);
    if(a>0)return .5*(std::erfc(a)-std::erfc(b));
    if(b<0)return .5*(std::erfc(-b)-std::erfc(-a));
    return .5*(std::erf(b)-std::erf(a));
}
// All detector/run calibration values are supplied explicitly, with no fitted defaults.
struct Calibration {
    double juno_days{}, juno_efficiency{}, juno_protons{}, juno_norm_sigma{}, juno_near_rate_scale{}, juno_far_rate_scale{};
    double near_power_gw{}, near_baseline_km{}, far_power_gw{}, far_baseline_km{};
    double tao_on_days{}, tao_off_days{}, tao_efficiency{}, tao_efficiency_sigma{}, tao_protons{}, tao_rate_scale{};
    double tao_power_gw{}, tao_baseline_km{}, density_mean{}, density_sigma{}, juno_scale_sigma{}, tao_scale_sigma{};
    double pileup_fraction{}, pileup_endpoint_mev{}, geo_th_u_ratio{}, geo_th_u_sigma{};
    std::array<double,5> background_rates{}, background_sigmas{}, background_shape{};
    std::array<double,3> juno_resolution{}, juno_resolution_sigmas{}, tao_resolution{}, tao_resolution_sigmas{};
    std::array<double,4> near_fission_fractions{}, far_fission_fractions{}, tao_fission_fractions{};
};
Calibration read_calibration(const std::string& path) {
    Calibration c;
#define SCALAR(key) {#key, std::span<double>(&c.key,1)}
#define VECTOR(key) {#key, c.key}
    std::map<std::string,std::span<double>> keys{
        SCALAR(juno_days), SCALAR(juno_efficiency), SCALAR(juno_protons), SCALAR(juno_norm_sigma), SCALAR(juno_near_rate_scale), SCALAR(juno_far_rate_scale),
        SCALAR(near_power_gw), SCALAR(near_baseline_km), SCALAR(far_power_gw), SCALAR(far_baseline_km),
        SCALAR(tao_on_days), SCALAR(tao_off_days), SCALAR(tao_efficiency), SCALAR(tao_efficiency_sigma),
        SCALAR(tao_protons), SCALAR(tao_rate_scale), SCALAR(tao_power_gw), SCALAR(tao_baseline_km),
        SCALAR(density_mean), SCALAR(density_sigma), SCALAR(juno_scale_sigma), SCALAR(tao_scale_sigma),
        SCALAR(pileup_fraction), SCALAR(pileup_endpoint_mev), SCALAR(geo_th_u_ratio), SCALAR(geo_th_u_sigma),
        VECTOR(background_rates), VECTOR(background_sigmas), VECTOR(background_shape),
        VECTOR(juno_resolution), VECTOR(juno_resolution_sigmas), VECTOR(tao_resolution), VECTOR(tao_resolution_sigmas),
        VECTOR(near_fission_fractions), VECTOR(far_fission_fractions), VECTOR(tao_fission_fractions)};
#undef VECTOR
#undef SCALAR
    std::ifstream in(path);
    if(!in)throw std::runtime_error("Cannot read model config: "+path);
    for(std::string line;std::getline(in,line);){
        if(const auto comment=line.find('#');comment!=std::string::npos)line.resize(comment);
        std::istringstream row(line);std::string key, token;
        if(!(row>>key))continue;
        const auto found=keys.find(key);
        if(found==keys.end())throw std::runtime_error("Unknown or repeated model config key: "+key);
        for(auto& v:found->second){
            if(!(row>>token))throw std::runtime_error("Missing model config value: "+key);
            if(key=="background_sigmas"&&token=="inf"){v=std::numeric_limits<double>::infinity();continue;}
            std::size_t n=0;
            try{v=std::stod(token,&n);}catch(const std::exception&){throw std::runtime_error("Invalid model config value: "+key);}
            if(n!=token.size()||!std::isfinite(v)||v<0)throw std::runtime_error("Invalid model config value: "+key);
        }
        if(row>>token)throw std::runtime_error("Extra model config value: "+key);
        keys.erase(found);
    }
    if(in.bad())throw std::runtime_error("Cannot read model config: "+path);
    if(!keys.empty())throw std::runtime_error("Missing model config key: "+keys.begin()->first);
    for(auto v:{c.juno_days,c.juno_efficiency,c.juno_protons,c.juno_near_rate_scale,c.juno_far_rate_scale,c.near_power_gw,c.near_baseline_km,
                c.far_power_gw,c.far_baseline_km,c.tao_on_days,c.tao_off_days,c.tao_efficiency,c.tao_protons,
                c.tao_rate_scale,c.tao_power_gw,c.tao_baseline_km,c.density_sigma,c.pileup_endpoint_mev,
                c.juno_resolution[0],c.juno_resolution[1],c.tao_resolution[0],c.tao_resolution[1]})
        if(!(v>0))throw std::runtime_error("Expected positive exposure, normalization, baseline or response in model config");
    if(c.juno_efficiency>1||c.tao_efficiency>1||c.pileup_fraction>1||c.geo_th_u_sigma>.2||c.density_mean<1||c.density_mean>4)
        throw std::runtime_error("Out-of-range efficiency, pileup, geo pull or density in model config");
    for(auto v:c.background_sigmas)if(!(v>0))throw std::runtime_error("Expected positive background_sigmas or inf");
    for(const auto& f:{c.near_fission_fractions,c.far_fission_fractions,c.tao_fission_fractions})
        if(std::abs(std::accumulate(f.begin(),f.end(),0.)-1)>1e-8)throw std::runtime_error("Fission fractions must sum to one");
    return c;
}

double dot(const Vec& a,const Vec& b){return std::inner_product(a.begin(),a.end(),b.begin(),0.0);}
}

struct Model::Impl {
    Options o;
    Calibration c;
    std::unique_ptr<jade_nl::Inputs> nl;
    double ratio;
    Vec energy,prompt,deposit, geo_u, geo_th;
    Matrix flux,leak,jresponse,tresponse,bg,seg;
    Matrix compress(const Matrix& fine) const {
        Matrix z(fine.rows,seg.cols);
        for(std::size_t k=0;k<fine.cols;++k)for(std::size_t j=0;j<seg.cols;++j)if(seg(k,j)!=0.)for(std::size_t i=0;i<fine.rows;++i)z(i,j)+=fine(i,k)*seg(k,j);
        return z;
    }
    Vec jraw_near,jraw_far,traw;
    Vec jkey,tkey;
    bool have_profile = false;
    DayaBayConstraint dyb;
    explicit Impl(const Options& options):o(options){
        require_inputs(o);
        if(o.dataset!="207d"||o.ordering!="NO"||o.source_width!=.04)
            throw std::invalid_argument("Matched model requires 207d NO and source width .04");
        if(o.inner_maxiter<1||!std::isfinite(o.inner_tol)||!(o.inner_tol>0))
            throw std::invalid_argument("Invalid inner solver options");
        c=read_calibration(o.model_config);
        ratio=c.tao_on_days/c.tao_off_days;
        if(!std::isfinite(ratio)||!(ratio>0))throw std::runtime_error("Invalid TAO on/off exposure ratio");
        nl=std::make_unique<jade_nl::Inputs>(o.nl,true);
        const auto count=static_cast<std::size_t>(std::ceil((12-1.806)/o.source_width));
        const double width=(12-1.806)/static_cast<double>(count);
        for(std::size_t k=0;k<count;++k){energy.push_back(1.806+(static_cast<double>(k)+.5)*width);prompt.push_back(energy.back()-.784);}
        flux=Matrix(4,count);
        for(std::size_t isotope=0;isotope<isotopes.size();++isotope){
            const auto path=flux_path(o.flux_dir,isotopes[isotope]);
            std::ifstream in(path);if(!in)throw std::runtime_error("Cannot read flux: "+path.string());
            Vec en,fl;std::string line;
            while(std::getline(in,line)){
                if(const auto comment=line.find('#');comment!=std::string::npos)line.resize(comment);
                std::istringstream row(line);row>>std::ws;if(row.eof())continue;
                std::array<double,5> v{};
                for(auto& entry:v)
                    if(!(row>>entry)||!std::isfinite(entry))throw std::runtime_error("Invalid flux row: "+path.string());
                const double e=v[0]*1000;
                if(!std::isfinite(e)||e<0||v[4]<0||(!en.empty()&&e<=en.back()))
                    throw std::runtime_error("Invalid flux energy or value: "+path.string());
                en.push_back(e);fl.push_back(v[4]);
            }
            if(in.bad()||en.size()<2)throw std::runtime_error("Incomplete flux table: "+path.string());
            for(std::size_t k=0;k<count;++k){
                const double e=energy[k];if(e<en.front()||e>en.back())continue;
                const auto hi=std::min<std::size_t>(std::lower_bound(en.begin(),en.end(),e)-en.begin(),en.size()-1);
                const auto r=std::max<std::size_t>(1,hi);const double t=(e-en[r-1])/(en[r]-en[r-1]);
                flux(isotope,k)=fl[r-1]*(1-t)+fl[r]*t;
            }
        }
        constexpr std::array<double, 4> dyb_fractions{0.564, 0.076, 0.304, 0.056};
        Vec mixture(count, 0.);
        for (std::size_t k = 0; k < count; ++k)
            for (std::size_t i = 0; i < dyb_fractions.size(); ++i)
                mixture[k] += dyb_fractions[i] * flux(i,k);
        dyb=load_daya_bay_prompt(o.dyb_prompt_file,count,o.flux_dir,mixture);
        jraw_near=raw(c.near_power_gw,c.near_baseline_km,c.near_fission_fractions,c.juno_days,c.juno_protons,c.juno_efficiency,width);
        jraw_far=raw(c.far_power_gw,c.far_baseline_km,c.far_fission_fractions,c.juno_days,c.juno_protons,c.juno_efficiency,width);
        traw=raw(c.tao_power_gw,c.tao_baseline_km,c.tao_fission_fractions,c.tao_on_days,c.tao_protons,c.tao_efficiency,width);
        for(auto& v:jraw_far)v*=c.juno_far_rate_scale;
        for(auto& v:traw)v*=c.tao_rate_scale;
        seg=Matrix(count,26);
        for(std::size_t k=0;k<count;++k){
            const double a=1.806+k*width,b=1.806+(k+1)*width;
            double sum=0;
            for(std::size_t j=0;j<26;++j){const double l=1.806+.3*j,h=j==25?12.:l+.3; seg(k,j)=std::max(0.,std::min(b,h)-std::max(a,l))/width;sum+=seg(k,j);}
            if(std::abs(sum-1)>1e-11)throw std::runtime_error("Segment coverage");
        }
        std::ifstream low(o.low);
        for(std::size_t k=0;k<count;++k){
            double e, factor;
            if(!(low>>e>>factor)||!std::isfinite(e)||std::abs(e-energy[k])>1e-10||!std::isfinite(factor)||factor<=0)
                throw std::runtime_error("Invalid low-energy correction grid: "+o.low);
            jraw_near[k]*=factor;jraw_far[k]*=factor;
        }
        std::string extra;
        if(low>>extra || low.bad())throw std::runtime_error("Invalid low-energy correction table");
        for(auto& v:jraw_near)v*=c.juno_near_rate_scale;
        Matrix r(dyb.rank,count);r.a=dyb.R;dyb.R=compress(r).a;dyb.nq=seg.cols;
        {
            auto f=open(o.leakage);const auto* h=dynamic_cast<TH2*>(f->Get("Normalized/Energy_leakage_FV800"));
            if(!h||h->GetNbinsX()<2||h->GetNbinsY()<1)throw std::runtime_error("Missing or empty leakage TH2");
            Vec centers;for(int i=1;i<=h->GetNbinsX();++i)centers.push_back(h->GetXaxis()->GetBinCenter(i));
            for(int i=1;i<=h->GetNbinsY();++i)deposit.push_back(h->GetYaxis()->GetBinCenter(i));
            leak=Matrix(deposit.size(),count);
            for(std::size_t k=0;k<count;++k){
                auto r=static_cast<std::size_t>(std::lower_bound(centers.begin(),centers.end(),prompt[k])-centers.begin());
                r=std::clamp<std::size_t>(r,1,centers.size()-1);
                const double fraction=(prompt[k]-centers[r-1])/(centers[r]-centers[r-1]);double sum=0;
                for(std::size_t j=0;j<deposit.size();++j){
                    const double v=h->GetBinContent(static_cast<int>(r),static_cast<int>(j+1))*(1-fraction)+h->GetBinContent(static_cast<int>(r+1),static_cast<int>(j+1))*fraction;
                    if(v<0||!std::isfinite(v))throw std::runtime_error("Invalid leakage entry");
                    leak(j,k)=v;sum+=v;
                }
                if(sum>1+1e-9)throw std::runtime_error("Invalid leakage column normalization");
            }
        }
    }
    // Leading-order IBD cross section; also used by the prompt source basis.
    static double ibd_sigma(double e){
        const double ee=e-1.29333236;
        return .0952e-42*std::max(ee,0.0)*std::sqrt(std::max(ee*ee-.51099895*.51099895,0.0));
    }
    Vec raw(double power,double baseline,const std::array<double,4>& fractions,double d,double np,double efficiency,double width)const{
        const std::array<double,4> fission_energy{202.36,205.99,211.12,214.26};
        const double rate=power*1e9*6.241509074e12/std::inner_product(fractions.begin(),fractions.end(),fission_energy.begin(),0.0);
        const double factor=rate/(4*pi*std::pow(baseline*1e5,2))*d*86400*np*efficiency*width;
        Vec out(energy.size());
        for(std::size_t k=0;k<energy.size();++k){
            double fl=0;for(std::size_t j=0;j<4;++j)fl+=fractions[j]*flux(j,k);
            const double sigma=ibd_sigma(energy[k]);
            out[k]=factor*fl*sigma;
        }
        return out;
    }
    void responses(const double* x,const Vec& jedges,const Vec& tedges){
        Vec key(x+6,x+14);
        if(key!=jkey){
            const jade_nl::JunoPulls pulls{x[7],x[8],x[9],x[10]};
            const auto model=nl->prepare_juno(nl->juno_parameters_from_pulls(pulls),jade_nl::Extrapolation::Linear);
            std::array<double,3> abc{};
            for(std::size_t j=0;j<3;++j)abc[j]=c.juno_resolution[j]+c.juno_resolution_sigmas[j]*x[11+j];
            if(abc[0]<=0||abc[1]<=0)throw std::runtime_error("Invalid JUNO resolution");
            // The normalized beta-like tail weights are independent of the endpoint.
            static const auto pile=[](){Vec weights(24);double sum=0.;for(std::size_t j=0;j<weights.size();++j){const double e=(j+.5)/weights.size();weights[j]=std::sqrt(e)*std::pow(1-e,2);sum+=weights[j];}for(auto& v:weights)v/=sum;return weights;}();
            Matrix result(jedges.size()-1,energy.size());double previous=-1;
            for(std::size_t k=0;k<prompt.size();++k){
                const double p=prompt[k];
                const double m=(p<1.022?p*model.fnl(1.022):model.evis(p))*(1+c.juno_scale_sigma*x[6]);
                if(m<=previous||!std::isfinite(m))throw std::runtime_error("Nonmonotone JUNO response");
                previous=m;
                const auto [a,b,d]=abc;
                const double s=std::sqrt(a*a*m+b*b*m*m+d*d);
                if(!(s>0)||!std::isfinite(s))throw std::runtime_error("Invalid JUNO response sigma");
                for(std::size_t i=0;i<result.rows;++i){
                    const double lo=jedges[i],hi=jedges[i+1];
                    const double g=gaussian(lo,hi,m,s);
                    if(c.pileup_fraction==0){result(i,k)=g;continue;}
                    double tail=0.;
                    for(std::size_t j=0;j<pile.size();++j)tail+=pile[j]*gaussian(lo,hi,m+(j+.5)*c.pileup_endpoint_mev/pile.size(),s);
                    result(i,k)= (1-c.pileup_fraction)*g+c.pileup_fraction*tail;
                }
            }
            jresponse=std::move(result);jkey=std::move(key);
        }
        key=Vec(x+15,x+24);
        if(key!=tkey){
            const jade_nl::TaoPulls pulls{x[16],x[17],x[18],x[19],x[20]};
            std::array<double,3> abc{};
            for(std::size_t j=0;j<3;++j)abc[j]=c.tao_resolution[j]+c.tao_resolution_sigmas[j]*x[21+j];
            if(abc[0]<=0||abc[1]<=0)throw std::runtime_error("Invalid TAO resolution");
            Matrix result(tedges.size()-1,energy.size());double previous=-1;
            // Gaussian x leakage: visit only reconstructed bins within six sigma.
            // The omitted Gaussian tail is <=1.98e-9 per deposited-energy column.
            for(std::size_t d=0;d<deposit.size();++d){
                const double e=deposit[d],m=e*nl->tao_fnl(std::clamp(e,1.022,11.992),pulls)*(1+c.tao_scale_sigma*x[15]);
                if(m<=previous||!std::isfinite(m))throw std::runtime_error("Nonmonotone TAO response");
                previous=m;
                const double s=std::sqrt(abc[0]*abc[0]*m+abc[1]*abc[1]*m*m+abc[2]*abc[2]);
                if(!(s>0)||!std::isfinite(s))throw std::runtime_error("Invalid TAO response sigma");
                const auto first=static_cast<std::size_t>(std::max<std::ptrdiff_t>(0,std::upper_bound(tedges.begin(),tedges.end(),m-6*s)-tedges.begin()-1));
                const auto last=std::min(result.rows,static_cast<std::size_t>(std::lower_bound(tedges.begin(),tedges.end(),m+6*s)-tedges.begin()));
                for(std::size_t i=first;i<last;++i){const double g=gaussian(tedges[i],tedges[i+1],m,s);for(std::size_t k=0;k<energy.size();++k)result(i,k)+=g*leak(d,k);}
            }
            tresponse=std::move(result);tkey=std::move(key);
        }
    }
};

Model::Model(const Options& options):impl_(std::make_unique<Impl>(options)){
    TDirectory::TContext context;
    auto& p=*impl_;auto f=open(p.o.root);
    data=histogram(*f,"juno/data",edges);integers(data);
    const std::array<std::string,5> names{"lihe","geo","wr","bipo214","other"};
    p.bg=Matrix(data.size(),5);
    for(std::size_t j=0;j<5;++j){Vec e;const auto v=histogram(*f,"juno/prefit/"+names[j],e);same_edges(e,edges);
        const double total=std::accumulate(v.begin(),v.end(),0.0);if(total<=0)throw std::runtime_error("Empty background template");
        for(std::size_t i=0;i<data.size();++i)p.bg(i,j)=v[i]/total*p.c.background_rates[j]*p.c.juno_days;
    }
    if (!p.o.geo.empty()) {
        auto fgeo=open(p.o.geo);
        auto shape=[&](const char* name){
            const auto* h=fgeo->Get<TH1>(name);
            if(!h||std::string(h->GetXaxis()->GetTitle()).find("Visible Energy")==std::string::npos)throw std::runtime_error("Invalid geo shape axis");
            Vec g(data.size());
            for(int k=1;k<=h->GetNbinsX();++k){
                const double a=h->GetBinLowEdge(k),b=h->GetBinLowEdge(k+1),v=h->GetBinContent(k);
                if(!std::isfinite(v)||v<0)throw std::runtime_error("Invalid geo shape bin");
                for(std::size_t i=1;i<g.size();++i)g[i]+=v*std::max(0.,std::min(b,edges[i+1])-std::max(a,edges[i]))/(b-a);
            }
            const double sum=std::accumulate(g.begin(),g.end(),0.);
            if(!(sum>0)||std::abs(sum-h->Integral())>1e-8)throw std::runtime_error("Geo rebin loses events");
            for(auto& v:g)v/=sum;
            return g;
        };
        p.geo_u=shape("GeoNuU238");p.geo_th=shape("GeoNuTh232");
    }
    {
        if(data.size()<2||std::abs(edges[0])>1e-10||std::abs(edges[1]-.7)>1e-10||data[0]!=0)throw std::runtime_error("Invalid JUNO pad");
        for(std::size_t j=0;j<5;++j)if(p.bg(0,j)!=0)throw std::runtime_error("Nonzero background pad");
    }
    tao_on=histogram(*f,"tao/data",tao_edges);Vec te;tao_off=histogram(*f,"tao/background",te);same_edges(te,tao_edges);
    for(auto& v:tao_off)v/=p.ratio;
    integers(tao_on);integers(tao_off);
    q.assign(p.seg.cols,1);
    off_background=tao_off;
    if(p.o.verbose)std::cerr<<"Matched model: explicit calibration, leading-order IBD, fixed reactor rate scales.\n";

}
Model::~Model()=default;
Model::Model(Model&&) noexcept=default;
Model& Model::operator=(Model&&) noexcept=default;
ProfileState Model::profile_state() const { return {q, off_background, impl_->have_profile}; }
void Model::restore_profile(const ProfileState& state) {
    if(state.q.size()!=q.size() || (state.have_profile && state.off_background.size()!=tao_on.size()))
        throw std::invalid_argument("Incompatible profile state");
    q=state.q; off_background=state.off_background; impl_->have_profile=state.have_profile;
}
void Model::reset_profile() { q.assign(q.size(),1.); off_background.clear(); impl_->have_profile=false; }
std::vector<double> Model::seed()const{
    Vec x(dimension(),0);x[0]=.307;x[1]=(1-std::sqrt(1-.0851))/2;x[2]=7.5;x[3]=2.541;x[4]=impl_->c.density_mean;
    for(std::size_t i=24;i<29;++i)x[i]=1;
    return x;
}
bool Model::fixed(std::size_t i)const{
    if(i>=dimension())throw std::out_of_range("Coordinate index");
    return i==alpha_index || (i==30 && impl_->geo_u.empty());
}
std::pair<double,double> Model::bounds(std::size_t i)const{
    if(fixed(i))return {0,0};
    if(i==0)return {.15,.5};
    if(i==1)return {.005,.06};
    if(i==2)return {4,10};
    if(i==3)return {1.8,3};
    if(i==4)return {1,4};
    if(i==30)return {-5,5};
    if(i>=24)return {0,8};
    return {-5,5};
}

double Model::evaluate(const double* x){ return objective(x,true); }
double Model::daya_bay_reference_chi2() const noexcept {return impl_->dyb.chi2_reference;}
double Model::fixed_inner_objective(const double* x,const ProfileState& state){
    if(!state.have_profile)throw std::invalid_argument("Envelope requires converged inner state");
    const auto saved=profile_state();const auto saved_stats=stats;
    ++fixed_objective_calls;
    try{
        restore_profile(state);
        const double value=objective(x,false);
        restore_profile(saved);stats=saved_stats;
        if(!std::isfinite(value)||value>=1e11)throw std::runtime_error("Invalid fixed-inner objective");
        return value;
    }catch(...){restore_profile(saved);stats=saved_stats;throw;}
}
double Model::objective(const double* x,bool solve){
    if(solve)++stats.evaluations;
    stats.success=false;stats.inner_iterations=0;stats.stationarity=std::numeric_limits<double>::infinity();
    stats.chi2_juno=stats.chi2_tao_on=stats.chi2_tao_off=stats.chi2_dyb=stats.prior=0;
    try{
        if(!x)throw std::invalid_argument("Null parameter pointer");
        for(std::size_t i=0;i<dimension();++i){const auto b=bounds(i);if(!std::isfinite(x[i])||x[i]<b.first||x[i]>b.second)throw std::invalid_argument("Parameter outside bounds at "+std::to_string(i));}
        auto& p=*impl_;const double ratio=p.ratio;p.responses(x,edges,tao_edges);
        Matrix aj=p.jresponse,at=p.tresponse;
        const auto near=pee(p.energy,p.c.near_baseline_km,x),far=pee(p.energy,p.c.far_baseline_km,x);
        for(std::size_t k=0;k<p.energy.size();++k){const double v=(p.jraw_near[k]*near[k]+p.jraw_far[k]*far[k])*(1+p.c.juno_norm_sigma*x[5]);for(std::size_t i=0;i<aj.rows;++i)aj(i,k)*=v;}
        {const auto survival=pee(p.energy,p.c.tao_baseline_km,x);for(std::size_t k=0;k<p.energy.size();++k){const double v=p.traw[k]*survival[k]*(1+(p.c.tao_efficiency_sigma/p.c.tao_efficiency)*x[14]);for(std::size_t i=0;i<at.rows;++i)at(i,k)*=v;}}
        aj=p.compress(aj);at=p.compress(at);
        juno_background.assign(data.size(),0);Vec variance(data.size(),0);
        for(std::size_t i=0;i<data.size();++i)for(std::size_t j=0;j<5;++j){const double ratio_thu=p.c.geo_th_u_ratio*(1+p.c.geo_th_u_sigma*x[30]);
            const double base=j==1&&!p.geo_u.empty()?p.c.background_rates[1]*p.c.juno_days*(p.geo_u[i]+ratio_thu*p.geo_th[i])/(1+ratio_thu):p.bg(i,j);
            const double b=base*x[24+j];juno_background[i]+=b;variance[i]+=b*b*p.c.background_shape[j]*p.c.background_shape[j];}
        const std::size_t nq=q.size(),nb=tao_on.size(),n=nq+nb;
        Vec bscale(nb),scale(n,1),initial(n,1);
        // Reuse only a previously KKT-converged solution. Every new point still
        // has to pass the same unscaled projected-gradient test.
        const bool warm=p.have_profile && off_background.size()==nb;
        if(warm)for(std::size_t k=0;k<nq;++k)initial[k]=q[k];
        for(std::size_t i=0;i<nb;++i){bscale[i]=std::max(tao_off[i],1.0);initial[nq+i]=(warm?off_background[i]:tao_off[i])/bscale[i];}
        const auto objective=[&](const Vec& z,Vec& grad){
            Vec source(nq);for(std::size_t k=0;k<nq;++k)source[k]=z[k]*scale[k];
            auto jm=aj.multiply(source),tm=at.multiply(source);grad.assign(n,0);
            double jval=0,onval=0,offval=0;
            for(std::size_t i=1;i<data.size();++i){const auto term=cnp(data[i],jm[i]+juno_background[i],variance[i]);jval+=term.first;for(std::size_t k=0;k<nq;++k)grad[k]+=aj(i,k)*term.second;}
            for(std::size_t i=0;i<nb;++i){const double b=z[nq+i]*scale[nq+i]*bscale[i];const auto on=cnp(tao_on[i],tm[i]+ratio*b),off=cnp(tao_off[i],b);onval+=on.first;offval+=off.first;
                for(std::size_t k=0;k<nq;++k)grad[k]+=at(i,k)*on.second;
                grad[nq+i]=bscale[i]*(ratio*on.second+off.second);
            }
            stats.chi2_juno=jval;stats.chi2_tao_on=onval;stats.chi2_tao_off=offval;
            // Daya Bay yield constraint, shared by the same source multipliers.
            const auto dybres=p.dyb.residual(source);const double dybval=dot(dybres,dybres);
            stats.chi2_dyb=dybval;
            for(std::size_t k=0;k<n;++k)grad[k]*=scale[k];
            for(std::size_t m=0;m<p.dyb.rank;++m){
                const double two=2*dybres[m];const double* row=p.dyb.R.data()+m*p.dyb.nq;
                for(std::size_t k=0;k<nq;++k)grad[k]+=two*row[k]*scale[k];
            }
            return jval+onval+offval+dybval;
        };
        // Only used when total-objective subtraction is roundoff limited.
        const auto relative=[&](const Vec& base,const Vec& trial){
            using LD=long double;
            Vec source(nq), delta(nq);
            for(std::size_t k=0;k<nq;++k){source[k]=base[k]*scale[k];delta[k]=trial[k]*scale[k]-source[k];}
            const auto jm=aj.multiply(source), tm=at.multiply(source);
            const auto mv=[&](const double* row,const Vec& dv){
                LD sum=0;for(std::size_t k=0;k<nq;++k)sum+=static_cast<LD>(row[k])*dv[k];return sum;
            };
            LD sum=0;
            for(std::size_t i=1;i<aj.rows;++i)sum+=cnp_difference(data[i],jm[i]+juno_background[i],mv(aj.a.data()+i*nq,delta),variance[i]);
            for(std::size_t i=0;i<nb;++i){
                const double b=base[nq+i]*scale[nq+i]*bscale[i];
                const LD db=static_cast<LD>(trial[nq+i]*scale[nq+i]*bscale[i])-b;
                sum+=cnp_difference(tao_on[i],tm[i]+ratio*b,mv(at.a.data()+i*nq,delta)+ratio*db,0);
                sum+=cnp_difference(tao_off[i],b,db,0);
            }
            {
                const auto res=p.dyb.residual(source);
                for(std::size_t m=0;m<p.dyb.rank;++m){
                    const LD d=mv(p.dyb.R.data()+m*nq,delta);sum+=d*(2*res[m]+d);
                }
            }
            return sum;
        };
        {
            for(std::size_t k=0;k<nq;++k){double curvature=0;
                for(std::size_t i=1;i<aj.rows;++i)curvature+=2*aj(i,k)*aj(i,k)/std::max(data[i]+variance[i],1.0);
                for(std::size_t i=0;i<nb;++i)curvature+=2*at(i,k)*at(i,k)/std::max(tao_on[i],1.0);
                curvature+=p.dyb.curvature(k);
                scale[k]=curvature>0?1/std::sqrt(curvature):1;
            }
            for(std::size_t i=0;i<nb;++i)scale[nq+i]=1/std::sqrt(bscale[i]*bscale[i]*(2*ratio*ratio/std::max(tao_on[i],1.0)+2/std::max(tao_off[i],1.0)));
        }
        Vec z(n),g;for(std::size_t k=0;k<n;++k)z[k]=initial[k]/scale[k];
        double value=objective(z,g);
        if(!std::isfinite(value) || !std::all_of(g.begin(),g.end(),[](double v){return std::isfinite(v);}))
            throw std::runtime_error("Nonfinite inner objective or gradient");
        if(solve) {
            // Active-set Newton with analytic CNP curvature and Armijo search.
            // Eliminate independent off-backgrounds by a Schur complement.
            // KKT is tested in physical q,b/max(off,1), not scaled coordinates.
            for(int iteration=0;iteration<=p.o.inner_maxiter;++iteration){
                double kkt=0;Vec projected=g;
                for(std::size_t k=0;k<n;++k){if(z[k]<=0 && g[k]>0)projected[k]=0;kkt=std::max(kkt,std::abs(projected[k]/scale[k]));}
                stats.stationarity=kkt;stats.inner_iterations=iteration;
                if(kkt<=p.o.inner_tol){stats.success=true;break;}
                if(iteration==p.o.inner_maxiter)break;
                Vec source(nq);for(std::size_t k=0;k<nq;++k)source[k]=z[k]*scale[k];
                const auto jm=aj.multiply(source),tm=at.multiply(source);
                TMatrixDSym hessian(static_cast<int>(nq));hessian.Zero();
                TVectorD rhs(static_cast<int>(nq));
                for(std::size_t k=0;k<nq;++k)rhs[static_cast<int>(k)]=-g[k];
                Vec bdiag(nb),crossfactor(nb);
                const auto rankone=[&](const Matrix& a,std::size_t i,double weight){
                    if(weight==0)return;
                    std::vector<std::size_t> indices;Vec row;
                    for(std::size_t k=0;k<nq;++k){const double v=a(i,k)*scale[k];if(v!=0){indices.push_back(k);row.push_back(v);}}
                    for(std::size_t k=0;k<indices.size();++k){const double v=weight*row[k];
                        for(std::size_t l=0;l<=k;++l)hessian(static_cast<int>(indices[k]),static_cast<int>(indices[l]))+=v*row[l];}
                };
                const auto rankone_flat=[&](const double* row,double weight){
                    if(weight==0)return;
                    std::vector<std::size_t> indices;Vec scaled;
                    for(std::size_t k=0;k<nq;++k){const double v=row[k]*scale[k];if(v!=0){indices.push_back(k);scaled.push_back(v);}}
                    for(std::size_t k=0;k<indices.size();++k){const double v=weight*scaled[k];
                        for(std::size_t l=0;l<=k;++l)hessian(static_cast<int>(indices[k]),static_cast<int>(indices[l]))+=v*scaled[l];}
                };
                for(std::size_t i=1;i<aj.rows;++i)rankone(aj,i,cnp_curvature(data[i],jm[i]+juno_background[i],variance[i]));
                for(std::size_t i=0;i<nb;++i){
                    const double bs=bscale[i]*scale[nq+i],b=z[nq+i]*bs;
                    const double oncurv=cnp_curvature(tao_on[i],tm[i]+ratio*b),offcurv=cnp_curvature(tao_off[i],b);
                    const bool active=z[nq+i]<=0 && g[nq+i]>0;
                    bdiag[i]=active?0:std::max(bs*bs*(ratio*ratio*oncurv+offcurv),1e-12);
                    crossfactor[i]=active?0:oncurv*ratio*bs;
                    const double effective=oncurv-(active?0:crossfactor[i]*crossfactor[i]/bdiag[i]);
                    rankone(at,i,std::max(0.0,effective));
                    if(!active)for(std::size_t k=0;k<nq;++k)rhs[static_cast<int>(k)]+=at(i,k)*scale[k]*crossfactor[i]*g[nq+i]/bdiag[i];
                }
                // 2 R^T R, added before the lower->upper symmetrization that
                // ROOT's Cholesky reads.
                for(std::size_t m=0;m<p.dyb.rank;++m)rankone_flat(p.dyb.R.data()+m*p.dyb.nq,2.0);
                for(std::size_t k=0;k<nq;++k)for(std::size_t l=0;l<k;++l)hessian(static_cast<int>(l),static_cast<int>(k))=hessian(static_cast<int>(k),static_cast<int>(l));
                Vec direction(n,0);
                // Levenberg damping stabilizes a singular free-source Hessian.
                // It changes only the search direction, never the likelihood.
                bool solved=false;
                for(double damping=(kkt<.01?1e-6:1e-3);damping<=1e3;damping*=10){
                    auto h=hessian;auto r=rhs;
                    for(std::size_t k=0;k<nq;++k){
                        h(static_cast<int>(k),static_cast<int>(k))+=damping;
                        if(z[k]<=0 && g[k]>0){for(std::size_t l=0;l<nq;++l){h(static_cast<int>(k),static_cast<int>(l))=0;h(static_cast<int>(l),static_cast<int>(k))=0;}h(static_cast<int>(k),static_cast<int>(k))=1;r[static_cast<int>(k)]=0;}
                    }
                    TDecompChol solver(h);
                    if(!solver.Solve(r))continue;
                    for(std::size_t k=0;k<nq;++k)direction[k]=r[static_cast<int>(k)];
                    for(std::size_t i=0;i<nb;++i){
                        if(bdiag[i]==0){direction[nq+i]=0;continue;}
                        double cross=0;for(std::size_t k=0;k<nq;++k)cross+=at(i,k)*scale[k]*direction[k];
                        direction[nq+i]=(-g[nq+i]-crossfactor[i]*cross)/bdiag[i];
                    }
                    for(std::size_t k=0;k<n;++k)if(z[k]<=0 && direction[k]<0)direction[k]=0;
                    if(dot(g,direction)<0){solved=true;break;}
                }
                if(!solved)for(std::size_t k=0;k<n;++k)direction[k]=-projected[k];
                Vec trial(n),nextg,step(n);double next=0,lambda=1;bool accepted=false;
                for(int search=0;search<80;++search){
                    for(std::size_t k=0;k<n;++k){trial[k]=std::max(0.0,z[k]+lambda*direction[k]);step[k]=trial[k]-z[k];}
                    const double slope=dot(g,step);
                    if(slope<0){
                        next=objective(trial,nextg);
                        if(armijo(value,next,slope,[&]{return relative(z,trial);})) {accepted=true;break;}
                    }
                    lambda*=.5;
                }
                if(!accepted){stats.message="Inner line search failed";break;}
                z=std::move(trial);g=std::move(nextg);value=next;
            }
            // Re-evaluate accepted solution: failed line searches may have overwritten parts.
            value=objective(z,g);
            if(!std::isfinite(value) || !std::all_of(g.begin(),g.end(),[](double v){return std::isfinite(v);}))
                throw std::runtime_error("Nonfinite final inner objective or gradient");
            stats.stationarity=0;
            for(std::size_t k=0;k<n;++k){
                const double projected=(z[k]<=0 && g[k]>0)?0:g[k]/scale[k];
                stats.stationarity=std::max(stats.stationarity,std::abs(projected));
            }
            stats.success=stats.stationarity<=p.o.inner_tol;
            for(std::size_t k=0;k<nq;++k)q[k]=z[k]*scale[k];
            off_background.resize(nb);for(std::size_t i=0;i<nb;++i)off_background[i]=z[nq+i]*scale[nq+i]*bscale[i];
            p.have_profile=stats.success;
            stats.message=stats.success?(warm?"Warm-start Newton profile; projected KKT tolerance satisfied":"Cold-start Newton profile; projected KKT tolerance satisfied"):"Inner profile not stationary: "+std::to_string(stats.stationarity);
        }
        juno_signal=aj.multiply(q);juno_prediction=juno_signal;
        for(std::size_t i=0;i<data.size();++i)juno_prediction[i]+=juno_background[i];
        tao_signal=at.multiply(q);
        tao_background.resize(nb);
        tao_prediction.resize(nb);
        for(std::size_t i=0;i<nb;++i){
            tao_background[i]=ratio*off_background[i];
            tao_prediction[i]=tao_signal[i]+tao_background[i];
        }
        double prior=p.geo_u.empty() ? 0.0 : x[30]*x[30];
        for(std::size_t i=5;i<24;++i)prior+=x[i]*x[i];
        for(std::size_t i=0;i<5;++i)prior+=std::pow((x[24+i]-1)*p.c.background_rates[i]/p.c.background_sigmas[i],2);
        prior+=std::pow((x[4]-p.c.density_mean)/p.c.density_sigma,2)+std::pow((4*x[1]*(1-x[1])-.0851)/.0024,2);
        const double center=.002466;
        prior+=std::pow((x[3]*1e-3-x[2]*1e-5-center)/.000060,2);
        stats.prior=prior;
        if((solve && !stats.success) || !std::isfinite(value+prior)){++stats.failures;return 1e12;}
        return value+prior;
    }catch(const std::exception& e){++stats.failures;stats.message=e.what();stats.success=false;return 1e12;}
}
} // namespace stdosc
