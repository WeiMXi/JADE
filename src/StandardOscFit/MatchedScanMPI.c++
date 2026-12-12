/// Native standard-oscillation scan: MPI tasks, Minuit2 and in-memory responses.
#include "NativeModel.h++"
#include "DataPaths.h++"
#include "DayaBayConstraint.h++"
#include "SolverNumerics.h++"
#include "DataPaths.h++"
#include "MatchedProvenance.h++"
#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <mpi.h>
#include <TROOT.h>
#include <RVersion.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <sstream>
#include <string>
#include <thread>
#include <vector>
#include <unistd.h>

namespace {
constexpr int Work=10, Stop=11, Result=12, Activity=13;
// idx sin2 dm21 chi2 converged status edm calls seconds seed inner kkt dyb_chi2
using Row=std::array<double,13>;
struct Run {
    stdosc::Options model;
    std::string output,parameters;
    std::vector<double> parameter_seed;
    double smin=.28,smax=.34,dmin=7.,dmax=8.;
    double gradient_scale=1., validation_tol=1e-3, seed_tol=1e-2;
    int ns=20,nd=20,calls=3000,seeds=2;
    bool fit=false;
};
Run parse(int argc,char**argv) {
    Run r;
    auto number=[&](int&i){if(++i>=argc)throw std::runtime_error("Missing option value");return std::string(argv[i]);};
    for(int i=1;i<argc;++i){std::string a=argv[i];
        if(stdosc::parse_input(r.model,a,[&]{return number(i);}))continue;
        if(a=="--dataset")r.model.dataset=number(i);
        else if(a=="--ordering")r.model.ordering=number(i);
        else if(a=="--parameters")r.parameters=number(i);
        else if(a=="--output")r.output=number(i);
        else if(a=="--source-width")r.model.source_width=std::stod(number(i));
        else if(a=="--sin2-min")r.smin=std::stod(number(i));
        else if(a=="--sin2-max")r.smax=std::stod(number(i));
        else if(a=="--dm21-min")r.dmin=std::stod(number(i));
        else if(a=="--dm21-max")r.dmax=std::stod(number(i));
        else if(a=="--sin2-steps")r.ns=std::stoi(number(i));
        else if(a=="--dm21-steps")r.nd=std::stoi(number(i));
        else if(a=="--max-calls")r.calls=std::stoi(number(i));
        else if(a=="--gradient-scale")r.gradient_scale=std::stod(number(i));
        else if(a=="--validation-tol")r.validation_tol=std::stod(number(i));
        else if(a=="--seed-tol")r.seed_tol=std::stod(number(i));
        else if(a=="--seeds")r.seeds=std::stoi(number(i));
        else if(a=="--inner-maxiter")r.model.inner_maxiter=std::stoi(number(i));
        else if(a=="--inner-tol")r.model.inner_tol=std::stod(number(i));
        else if(a=="--fit")r.fit=true;
        else if(a=="--scan"||a=="--diagnostics"){} // Candidate diagnostics are always written.
        else throw std::runtime_error("Unknown option: "+a);
    }
    if(!std::isfinite(r.gradient_scale)||r.gradient_scale<=0||!std::isfinite(r.validation_tol)||r.validation_tol<=0||!std::isfinite(r.seed_tol)||r.seed_tol<=0)throw std::runtime_error("Invalid numerical tolerances");
    if(r.output.empty()||r.ns<1||r.nd<1||r.ns>std::numeric_limits<int>::max()/r.nd||r.calls<1||r.seeds<1||r.seeds>5||
       !std::isfinite(r.smin)||!std::isfinite(r.smax)||!std::isfinite(r.dmin)||!std::isfinite(r.dmax)||
       r.smin<.15||r.smax>.5||r.dmin<4||r.dmax>10||r.smin>r.smax||r.dmin>r.dmax)
        throw std::runtime_error("Invalid grid options; --output NEW_DIRECTORY required");
    if(r.model.dataset!="207d"||r.model.ordering!="NO"||r.model.source_width!=.04)
        throw std::runtime_error("Matched scan requires 207d NO and source width .04");
    stdosc::require_inputs(r.model);
    if(!r.parameters.empty())r.parameter_seed=stdosc::read_indexed_parameters(r.parameters,stdosc::base_parameter_count);
    if(r.fit)r.ns=r.nd=1;
    return r;
}
std::string duration(double s){if(!std::isfinite(s))return "--:--:--";int n=std::max(0,int(s));char b[64];std::snprintf(b,sizeof b,"%02d:%02d:%02d",n/3600,n/60%60,n%60);return b;}
// Package-only output safety: I/O failures must not become numerical candidates.
std::ofstream checked_output(const std::string& path,std::ios::openmode mode=std::ios::out) {
    std::ofstream out;out.exceptions(std::ios::failbit|std::ios::badbit);out.open(path,mode);return out;
}
[[noreturn]] void fatalAbort(int rank,const std::exception& error) {
    std::cerr<<"rank "<<rank<<" fatal I/O: "<<error.what()<<'\n';
    MPI_Abort(MPI_COMM_WORLD,1);std::abort();
}
void help() {
    std::cout<<"StandardOscMatchedScanMPI --output NEW_DIRECTORY [--scan|--fit] [--parameters SEED29_TSV]\n"
        <<stdosc::input_usage
        <<"  --sin2-min X --sin2-max X --sin2-steps N --dm21-min X --dm21-max X --dm21-steps N\n"
          "  --seeds N --max-calls N --inner-tol X --inner-maxiter N\n"
          "  207d NO with DYB 2025 total prompt, alpha fixed at 1; use StandardOscMatchedReplay to replay 31 coordinates.\n"
          "  Status 0: individual validation; status 1: additional independent cross-start support.\n";
}
Row compute(int index,const Run&r,stdosc::Model&model,int rank) {
    double s=r.smin+(r.ns>1?(index/r.nd)*(r.smax-r.smin)/(r.ns-1):0);
    double d=r.dmin+(r.nd>1?(index%r.nd)*(r.dmax-r.dmin)/(r.nd-1):0);
    const int dim=static_cast<int>(model.dimension());
    auto start=r.parameter_seed.empty()?model.seed():r.parameter_seed;
    start.resize(dim,0.);
    for(int k=0;k<dim;++k)if(model.fixed(k))start[k]=model.bounds(k).first;
    model.reset_profile();
    if(!r.fit){start[0]=s;start[2]=d;}
    Row best{double(index),s,d,NAN,0.,-1.,NAN,0.,0.,0.,0.,0.,NAN};
    const auto began=MPI_Wtime();
    double last=began;int calls=0;
    auto telemetry=[&](int seed){
        const double now=MPI_Wtime();
        if(now-last<5.)return;
        last=now;
        std::array<double,6> activity{double(index),double(seed),double(calls),now-began,double(model.stats.inner_iterations),model.stats.stationarity};
        if(rank==0){auto log=checked_output(r.output+"/activity.tsv",std::ios::app);for(double v:activity)log<<v<<'\t';log<<'\n';log.close();}
        else MPI_Send(activity.data(),activity.size(),MPI_DOUBLE,0,Activity,MPI_COMM_WORLD);
    };
    struct Candidate { std::vector<double> x; double value=NAN,edm=NAN,kkt=NAN,dyb=NAN; int status=-1,inner=0; bool checked=false; };
    std::vector<Candidate> candidates;
    auto quality=checked_output(r.output+"/point_"+std::to_string(index)+"_quality.tsv");
    quality<<std::setprecision(17)<<"# seed chi2 status edm inner_valid cold_delta max_descent checked calls gradient_calls error\n";
    std::vector<std::vector<double>> starts;
    for(int seed=0;seed<r.seeds;++seed){
        auto x=start;
        if(seed)for(int k=0;k<dim;++k)if(!model.fixed(k)&&(r.fit||(k!=0&&k!=2))){
            const auto b=model.bounds(k);const double sign=(k+seed)%2?1.:-1.;
            x[k]=std::clamp(x[k]+sign*(k<5?.01:.15)*seed,b.first,b.second);
        }
        starts.push_back(std::move(x));
    }
    auto vectors=checked_output(r.output+"/point_"+std::to_string(index)+"_candidates.tsv");
    vectors<<std::setprecision(17)<<"# target candidate source_idx source_candidate p0..p"<<dim-1<<"; all outcomes, join quality by candidate\n";
    for(std::size_t seed=0;seed<starts.size();++seed){
        Candidate c;auto x=starts[seed];c.x=x;
        quality<<"# start "<<seed<<" source_idx -1 source_candidate "<<seed<<'\n';
        model.reset_profile();
        std::vector<double> valid_x=x;double valid_value=INFINITY;
        const auto fixed_begin=model.fixed_objective_calls;
        const double seed_begin=MPI_Wtime();
        int used=0,gradient_calls=0,limit=r.calls;double cold_delta=NAN,descent=NAN;std::string error="none";
        auto evaluate=[&](const double* p){
            if(used>=limit)throw std::runtime_error("profile_call_budget");
            ++used;++calls;telemetry(seed);
            double v=model.evaluate(p);
            if(!model.stats.success||!std::isfinite(v)||v>=1e11)return 1e12; // Reject infeasible trials.
            if(v<valid_value){valid_value=v;valid_x.assign(p,p+dim);}
            return v;
        };
        auto gradient=[&](const double* p,double* g){
            ++gradient_calls;
            // Establish the base first. Both sides of every stencil share this exact state.
            if(evaluate(p)>=1e11)throw std::runtime_error("Invalid gradient base: "+model.stats.message);
            const auto base=model.profile_state();std::vector<double> trial(p,p+dim);
            try{for(int k=0;k<dim;++k){g[k]=0;
                if(model.fixed(k)||(!r.fit&&(k==0||k==2)))continue;
                const auto b=model.bounds(k);
                g[k]=stdosc::derivative([&](double v){model.restore_profile(base);trial[k]=v;
                    double y=model.fixed_inner_objective(trial.data(),base);
                    trial[k]=p[k];return y;},p[k],b.first,b.second,stdosc::difference_step(k,p[k],r.gradient_scale));
            }}catch(...){model.restore_profile(base);throw;}
            model.restore_profile(base);
        };
        ROOT::Math::GradFunctor f(evaluate,dim,gradient);
        auto minimize=[&](const char* algorithm,int ceiling){
            limit=ceiling;
            std::unique_ptr<ROOT::Math::Minimizer> min(ROOT::Math::Factory::CreateMinimizer("Minuit2",algorithm));
            if(!min)throw std::runtime_error("ROOT minimizer unavailable");
            min->SetFunction(f);min->SetMaxFunctionCalls(r.calls);min->SetMaxIterations(r.calls);
            min->SetTolerance(1e-3);min->SetPrintLevel(0);min->SetStrategy(1);
            // No precision relaxation: explicit physical-coordinate differences resolve profiles.
            for(int k=0;k<dim;++k){const auto b=model.bounds(k);
                if(model.fixed(k)||(!r.fit&&(k==0||k==2)))min->SetFixedVariable(k,"p"+std::to_string(k),x[k]);
                else min->SetLimitedVariable(k,"p"+std::to_string(k),x[k],k<5?.001:.05,b.first,b.second);
            }
            try{min->Minimize();}catch(...){
                // Preserve only a legal best point for a bounded recovery attempt.
                x=valid_x;c.status=-2;c.edm=NAN;
                throw;
            }
            x.assign(min->X(),min->X()+dim);c.status=min->Status();c.edm=min->Edm();
        };
        int free=0;for(int k=0;k<dim;++k)if(!model.fixed(k)&&(r.fit||(k!=0&&k!=2)))++free;
        const int reserve=4*free+9,search=std::max(0,r.calls-reserve);
        try{
            try{minimize("Migrad",search*7/10);}catch(const std::ios_base::failure&){throw;}catch(const std::exception&e){error=e.what();}
            if(c.status!=0 && used<search){
                try{minimize("Simplex",search*8/10);}catch(const std::ios_base::failure&){throw;}catch(const std::exception&e){error=e.what();}
                try{minimize("Migrad",search);}catch(const std::ios_base::failure&){throw;}catch(const std::exception&e){error=e.what();}
            }
            limit=r.calls;c.x=x;
            auto validate=[&](const double* p){double value=evaluate(p);
                if(value>=1e11){
                    // Same objective/tolerance, independent initialization. A failed
                    // warm Newton line search is not evidence of infeasibility.
                    model.reset_profile();value=evaluate(p);
                }
                if(value>=1e11)throw std::runtime_error("Invalid validation profile");
                return value;
            };
            c.value=evaluate(x.data());if(c.value>=1e11)throw std::runtime_error("Invalid final profile");
            c.dyb=model.stats.chi2_dyb;
            const auto base=model.profile_state();
            c.kkt=model.stats.stationarity;c.inner=model.stats.inner_iterations;
            model.reset_profile();const double cold=validate(x.data());cold_delta=cold-c.value;
            descent=0;
            for(int k=0;k<dim;++k)if(!model.fixed(k)&&(r.fit||(k!=0&&k!=2))){
                const auto b=model.bounds(k);const auto st=stdosc::stencil(x[k],b.first,b.second,stdosc::difference_step(k,x[k],r.gradient_scale));
                for(double v:{st.left,st.right}){auto trial=x;trial[k]=v;model.restore_profile(base);
                    descent=std::max(descent,c.value-validate(trial.data()));}
            }
            {
                // Feasible finite-distance coordinate and coupled descent gates,
                // always with real inner re-profiling (not envelope values).
                for(int k=0;k<dim;++k)if(!model.fixed(k)&&(r.fit||(k!=0&&k!=2))){
                    const auto b=model.bounds(k);
                    for(double sign:{-1.,1.}){auto trial=x;trial[k]=std::clamp(x[k]+sign*10*stdosc::difference_step(k,x[k]),b.first,b.second);
                        model.restore_profile(base);descent=std::max(descent,c.value-validate(trial.data()));}
                }
                for(int direction=0;direction<3;++direction)for(double sign:{-1.,1.}){
                    auto trial=x;
                    for(int k=0;k<dim;++k)if(!model.fixed(k)&&(r.fit||(k!=0&&k!=2))){const auto b=model.bounds(k);
                        trial[k]=std::clamp(x[k]+sign*((k/(direction+1))%2?1.:-1.)*(direction==2?10:1)*stdosc::difference_step(k,x[k]),b.first,b.second);}
                    model.restore_profile(base);descent=std::max(descent,c.value-validate(trial.data()));
                }
            }
            c.checked=std::abs(cold_delta)<=r.validation_tol&&descent<=r.validation_tol;
        }catch(const std::ios_base::failure&){throw;}catch(const std::exception&e){error=e.what();}
        quality<<"# cost seed "<<seed<<" profiles "<<used<<" fixed_objectives "<<model.fixed_objective_calls-fixed_begin<<" dyb_chi2 "<<c.dyb<<" seconds "<<MPI_Wtime()-seed_begin<<'\n';
        quality<<seed<<' '<<c.value<<' '<<c.status<<' '<<c.edm<<' '<<(std::isfinite(c.value)&&c.value<1e11)<<' '<<cold_delta<<' '<<descent<<' '<<c.checked<<' '<<used<<' '<<gradient_calls<<' '<<std::quoted(error)<<'\n';quality.flush();
        c.x=x; // Also preserve failed/budget-exhausted candidates, never an empty vector.
        vectors<<index<<' '<<seed<<" -1 "<<seed;for(double v:c.x)vectors<<' '<<v;vectors<<'\n';vectors.flush();
        quality<<"# metrics "<<seed<<" kkt "<<c.kkt<<" inner "<<c.inner<<" dyb "<<c.dyb;
        quality<<" alpha 1";
        quality<<'\n';
        candidates.push_back(c);
    }
    // Run every independent seed. Status 1 requires independent cross-seed support.
    std::vector<double> accepted;
    for(std::size_t i=0;i<candidates.size();++i){const auto& c=candidates[i];bool supported=false;
        for(std::size_t j=0;j<candidates.size();++j)if(i!=j&&candidates[j].checked&&std::abs(c.value-candidates[j].value)<=r.seed_tol)supported=true;
        // Status 0 is accepted on its own individual validation; only status 1
        // additionally requires independent cross-seed support. Requiring
        // support for every 207d candidate discarded strictly lower minima
        // whenever the majority of seeds fell into a higher basin.
        const bool valid=c.checked&&std::isfinite(c.edm)&&c.edm<1e-2&&(c.status==0||(c.status==1&&supported));
        accepted.push_back(valid?c.value:NAN);
        quality<<"# certification "<<i<<" cross_seed "<<supported<<" accepted "<<valid<<'\n';
    }
    quality.close();
    const int chosen=stdosc::lowest_candidate(accepted);
    if(chosen>=0){const auto& c=candidates[chosen];
        best[1]=c.x[0];best[2]=c.x[2];best[3]=c.value;best[4]=1;best[5]=c.status;best[6]=c.edm;best[9]=chosen;best[10]=c.inner;best[11]=c.kkt;best[12]=c.dyb;
    }
    // Keep diagnostic candidates even when none are certified; never give them delta chi2.
    std::vector<double> values;for(const auto& c:candidates)values.push_back(c.value);
    const int diagnostic=chosen>=0?chosen:stdosc::lowest_candidate(values);
    if(diagnostic>=0){const auto& c=candidates[diagnostic];
        auto parameters=checked_output(r.output+"/point_"+std::to_string(index)+(chosen>=0?"_parameters.tsv":"_unaccepted_parameters.tsv"));
        parameters<<std::setprecision(17)<<"# index value\n";
        for(int k=0;k<dim;++k)parameters<<k<<'\t'<<c.x[k]<<'\n';
        parameters.close();
    }
    best[7]=calls;best[8]=MPI_Wtime()-began;
    return best;
}
}

int main(int argc,char**argv){
    MPI_Init(&argc,&argv);int rank=0,size=1;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&size);
    try{
        for(int i=1;i<argc;++i)if(std::string(argv[i])=="--help"){if(rank==0)help();MPI_Finalize();return 0;}
        auto r=parse(argc,argv);
        r.model.verbose=rank==0;
        stdosc::matched::require_root_version();
        if(rank==0)std::cerr<<"[runtime] ROOT "<<gROOT->GetVersion()<<" (compile/runtime matched), MPI ranks="<<size<<'\n';
        std::unique_ptr<stdosc::Model> model;
        int failed=0;std::string error;
        try{model=std::make_unique<stdosc::Model>(r.model);}catch(const std::exception&e){failed=1;error=e.what();}
        int any=0;MPI_Allreduce(&failed,&any,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
        if(any){if(failed)std::cerr<<"rank "<<rank<<" init: "<<error<<'\n';MPI_Abort(MPI_COMM_WORLD,2);}
        int output_bad=0;
        if(rank==0){try{if(std::filesystem::exists(r.output))throw std::runtime_error("Output exists");std::filesystem::create_directories(r.output);}catch(const std::exception&e){std::cerr<<e.what()<<'\n';output_bad=1;}}
        MPI_Bcast(&output_bad,1,MPI_INT,0,MPI_COMM_WORLD);if(output_bad){model.reset();MPI_Finalize();return 2;}
        std::vector<int> tasks;
        for(int i=0;i<r.ns*r.nd;++i)tasks.push_back(i);
        const int total=static_cast<int>(tasks.size());
        int exit_code=0;
        auto safe_compute=[&](int index){try{return compute(index,r,*model,rank);}catch(const std::ios_base::failure&e){fatalAbort(rank,e);}catch(const std::exception&e){std::cerr<<"rank "<<rank<<" task "<<index<<": "<<e.what()<<'\n';Row bad{};bad[0]=index;bad[1]=r.smin+(r.ns>1?(index/r.nd)*(r.smax-r.smin)/(r.ns-1):0);bad[2]=r.dmin+(r.nd>1?(index%r.nd)*(r.dmax-r.dmin)/(r.nd-1):0);bad[3]=NAN;bad[5]=-99;return bad;}};
        if(rank){while(true){int index;MPI_Status status;MPI_Recv(&index,1,MPI_INT,0,MPI_ANY_TAG,MPI_COMM_WORLD,&status);if(status.MPI_TAG==Stop)break;auto row=safe_compute(index);MPI_Send(row.data(),row.size(),MPI_DOUBLE,0,Result,MPI_COMM_WORLD);}}
        else{
            auto partial=checked_output(r.output+"/completed.tsv"),activity=checked_output(r.output+"/activity.tsv"),meta=checked_output(r.output+"/run.txt");
            if(!partial||!activity||!meta)throw std::runtime_error("Output open failed");
            meta<<std::setprecision(17)<<"native C++ MPI; no Python runtime\ndataset=207d\nordering=NO\nranks="<<size
                <<"\nsource_width="<<r.model.source_width<<"\nmax_calls="<<r.calls<<"\nseeds="<<r.seeds
                <<"\ninner_tol="<<r.model.inner_tol<<"\ninner_maxiter="<<r.model.inner_maxiter<<'\n';
            meta<<"run_kind="<<(r.fit?"fit":"scan")<<"\nparameter_count="<<model->dimension()<<'\n'
                <<"dyb_constraint=daya-bay-2025-total-prompt\ndyb_operator="<<stdosc::dyb_prompt_format
                <<"\ndyb_alpha_mode=fixed-1\ndyb_alpha=1\ndyb_chi2_reference_q1="<<model->daya_bay_reference_chi2()
                <<"\ndyb_source_convention="<<stdosc::dyb_prompt_convention<<"\nreactor_normalization=fixed_near_and_far_rate_scales\n";
            meta<<"geo_shape="<<stdosc::geo_mode(r.model)<<'\n';
            meta<<"solver=envelope-central-v2\ngradient_scale="<<r.gradient_scale<<"\nvalidation_tol="<<r.validation_tol
                <<"\nseed_tol="<<r.seed_tol<<"\nbudget=actual_profile_calls_per_seed_including_validation; status0_individual_status1_crossseed\n";
            stdosc::matched::identity(meta);
            std::map<int,Row> rows;
            std::set<int> done;
            int completed=0,next=0,active=0,bad=0;double begin=MPI_Wtime(),last_print=-1.;
            auto save=[&](const Row&row){int i=int(row[0]);if(!std::binary_search(tasks.begin(),tasks.end(),i)||!done.insert(i).second)throw std::runtime_error("Unexpected/duplicate result idx");rows[i]=row;++completed;if(!row[4])++bad;for(double v:row)partial<<std::setprecision(14)<<v<<'\t';partial<<'\n';partial.flush();};
            // Open the controlling terminal: MPI may make stderr a pipe even in a terminal.
            std::ofstream terminal;
            const bool interactive=isatty(STDERR_FILENO)||isatty(STDOUT_FILENO);
            if(!interactive)terminal.open("/dev/tty");
            const bool live=interactive||terminal.is_open();
            std::ostream& progress=terminal.is_open()?static_cast<std::ostream&>(terminal):std::cerr;
            auto display=[&](bool final){double t=MPI_Wtime()-begin;if(!final&&last_print>=0&&t-last_print<(live?.2:30.))return;last_print=t;double speed=t>0?completed/t:0;double eta=speed>0?(total-completed)/speed:NAN;
                if(live)progress<<"\r\033[2K";
                const int filled=24*completed/total;
                progress<<"Scan ["<<std::string(filled,'#')<<std::string(24-filled,'-')<<"] "<<completed<<'/'<<total<<" ("<<100.*completed/total<<"%) | "<<speed<<" pts/s | elapsed "<<duration(t)<<" | ETA "<<duration(eta)<<" | active "<<active<<" | failed "<<bad;
                if(!live||final)progress<<'\n';
                progress.flush();};
            display(false);
            if(size==1){for(int i=0;i<total;++i){active=1;save(safe_compute(tasks[i]));active=0;display(false);}}
            else{
                for(int w=1;w<size;++w){int index=next<total?tasks[next++]:-1;MPI_Send(&index,1,MPI_INT,w,index<0?Stop:Work,MPI_COMM_WORLD);if(index>=0)++active;}
                while(active){int flag=0;MPI_Status status;MPI_Iprobe(MPI_ANY_SOURCE,MPI_ANY_TAG,MPI_COMM_WORLD,&flag,&status);
                    if(!flag){display(false);std::this_thread::sleep_for(std::chrono::milliseconds(50));continue;}
                    if(status.MPI_TAG==Activity){std::array<double,6>a;MPI_Recv(a.data(),a.size(),MPI_DOUBLE,status.MPI_SOURCE,Activity,MPI_COMM_WORLD,MPI_STATUS_IGNORE);for(auto v:a)activity<<v<<'\t';activity<<'\n';activity.flush();}
                    else{Row row;MPI_Recv(row.data(),row.size(),MPI_DOUBLE,status.MPI_SOURCE,Result,MPI_COMM_WORLD,MPI_STATUS_IGNORE);save(row);int index=next<total?tasks[next++]:-1;MPI_Send(&index,1,MPI_INT,status.MPI_SOURCE,index<0?Stop:Work,MPI_COMM_WORLD);if(index<0)--active;display(false);}
                }
            }
            display(true);
            double minimum=INFINITY;for(int i:tasks)if(done.count(i)&&rows[i][4])minimum=std::min(minimum,rows[i][3]);
            auto out=checked_output(r.output+"/scan.tsv");out<<"# idx sin2theta12 dm21_1e5 chi2 converged minuit_status edm calls seconds seed inner_iterations stationarity delta_chi2_grid chi2_dyb\n";
            // Keep delta_chi2_grid in its documented 13th column and append the
            // Daya Bay component last so existing readers keep their indices.
            for(int i:tasks){for(std::size_t c=0;c<12;++c)out<<std::setprecision(14)<<rows[i][c]<<'\t';
                out<<std::setprecision(14)<<(rows[i][4]?rows[i][3]-minimum:NAN)<<'\t'<<rows[i][12]<<'\n';}
            if(out.is_open())out.close();
            partial.close();activity.close();meta.close();
            if(!std::isfinite(minimum)){exit_code=3;std::cerr<<"No converged points; do not interpret as confidence region.\n";}
        }
        MPI_Bcast(&exit_code,1,MPI_INT,0,MPI_COMM_WORLD);
        model.reset();MPI_Finalize();return exit_code;
    }catch(const std::exception&e){std::cerr<<"rank "<<rank<<": "<<e.what()<<'\n';MPI_Abort(MPI_COMM_WORLD,1);return 1;}
}
