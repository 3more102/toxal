#include "toxal/linalg/verified_gmres.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

using namespace toxal::linalg;
int main(int argc,char**argv){
    if(argc!=2)return 2;
    const std::string dir=argv[1];
    std::ofstream cases(dir+"/cases.csv"),matrix(dir+"/matrix.csv"),vectors(dir+"/vectors.csv"),steps(dir+"/steps.csv");
    if(!cases||!matrix||!vectors||!steps)return 2;
    cases<<"id,kind,n,preconditioner,outer_limit,inner_limit,restart,abs_tol,rel_tol,status,converged,initial_lo,initial_hi,final_lo,final_hi,target_lo,target_hi,evaluations,iterations,legacy_converged\n";
    matrix<<"id,row,col,value\n";vectors<<"id,index,b,x_initial,x_final,x_legacy\n";
    steps<<"id,step,inner_iterations,evaluations,inner_converged,accepted,scale,residual_lo,residual_hi\n";
    cases<<std::hexfloat;matrix<<std::hexfloat;vectors<<std::hexfloat;steps<<std::hexfloat;
    std::size_t id=0;
    const auto run=[&](const std::string& kind,const CsrMatrix&a,std::vector<double>b,
                       std::vector<double>x,const VerifiedGmresOptions&o){
        const auto r=solve_verified_gmres(a,b,o,x);
        SolverResult old;int old_status=-1;
        if(o.relative_tolerance==0 && o.absolute_tolerance>0){
            try{
                old=solve_gmres(a,b,{{o.inner_limit*o.outer_limit,0,o.absolute_tolerance,o.preconditioner},o.restart},x);
                old_status=old.converged?1:0;
            }catch(const std::runtime_error&){old_status=-1;}
        }
        cases<<id<<','<<kind<<','<<a.rows()<<','<<static_cast<int>(o.preconditioner)<<','
             <<o.outer_limit<<','<<o.inner_limit<<','<<o.restart<<','<<o.absolute_tolerance<<','<<o.relative_tolerance<<','
             <<static_cast<int>(r.status)<<','<<r.converged<<','<<r.initial_residual.lower<<','<<r.initial_residual.upper<<','
             <<r.final_residual.lower<<','<<r.final_residual.upper<<','<<r.target.lower<<','<<r.target.upper<<','
             <<r.residual_evaluations<<','<<r.total_inner_iterations<<','<<old_status<<'\n';
        a.for_each_nonzero([&](auto i,auto j,double v){matrix<<id<<','<<i<<','<<j<<','<<v<<'\n';});
        for(std::size_t i=0;i<b.size();++i){
            vectors<<id<<','<<i<<','<<b[i]<<','<<x[i]<<','<<r.solution[i]<<',';
            if(old.solution.size()==b.size()&&std::isfinite(old.solution[i]))vectors<<old.solution[i];
            vectors<<'\n';
        }
        for(std::size_t i=0;i<r.steps.size();++i){
            const auto&s=r.steps[i];
            steps<<id<<','<<i<<','<<s.inner_iterations<<','<<s.trial_evaluations<<','<<s.inner_converged<<','
                 <<s.accepted<<','<<s.scale<<','<<s.residual.lower<<','<<s.residual.upper<<'\n';
        }
        ++id;
    };
    for(int n:{4,8,16})for(int e:{-900,-500,0,500,900})for(auto p:{
        PreconditionerType::None,PreconditionerType::Jacobi,PreconditionerType::IncompleteLu0,
        PreconditionerType::SafeguardedIncompleteLu0})for(bool tight_budget:{false,true}){
        const double scale=std::scalbn(1.,e);
        std::vector<Triplet> entries;std::vector<double> b(n),x(n);
        const auto exact_x=[](int j){return static_cast<double>((j%7)-3)/8.;};
        for(int i=0;i<n;++i){
            // Independent exact dyadic manufactured RHS; no CSR multiply here.
            double rhs=0;
            const auto add=[&](int j,int value){
                entries.push_back({static_cast<std::size_t>(i),static_cast<std::size_t>(j),value*scale});
                rhs+=value*exact_x(j);
            };
            add(i,12+(i%3));if(i>0)add(i-1,-2);if(i+1<n)add(i+1,3);
            if(i+2<n)add(i+2,-1);
            b[i]=rhs*scale;
        }
        auto a=CsrMatrix::from_triplets(n,n,entries);
        VerifiedGmresOptions o;o.preconditioner=p;o.relative_tolerance=0;o.absolute_tolerance=std::scalbn(1.,e-40);
        o.inner_limit=tight_budget?1:100;o.outer_limit=tight_budget?2:8;o.restart=std::min(8,n);
        run(tight_budget?"budget":"manufactured",a,b,x,o);
    }
    VerifiedGmresOptions o;o.preconditioner=PreconditionerType::None;o.relative_tolerance=0;o.absolute_tolerance=1e-20;
    run("false_zero_scalar",CsrMatrix::from_triplets(1,1,{{0,0,3}}),{1},{1./3},o);
    for(int e:{48,50,52,54}){
        const double d=std::scalbn(1.,e);
        run("hidden_triangular",CsrMatrix::from_triplets(2,2,{{0,0,1},{0,1,d},{1,1,d}}),{d,d},{.015625,1},o);
    }
    // Deliberately difficult cancellation: unlike the triangular example,
    // a finite exact solution need not be recovered within the iteration cap.
    const double d=0x1p52;
    run("cancellation_stress",CsrMatrix::from_triplets(2,2,{{0,0,d},{0,1,d-1},{1,0,d-2},{1,1,d-1}}),
        {d,d-2},{1.25,-.25},o);
    const double tiny=std::numeric_limits<double>::denorm_min();
    o.absolute_tolerance=0;o.relative_tolerance=.25;
    run("subnormal_reject",CsrMatrix::from_triplets(1,1,{{0,0,.5}}),{tiny},{tiny},o);
    o.relative_tolerance=.5;
    run("subnormal_equal",CsrMatrix::from_triplets(1,1,{{0,0,.5}}),{tiny},{tiny},o);
    o.relative_tolerance=0;o.absolute_tolerance=1;
    run("overflow_reject",CsrMatrix::from_triplets(1,1,{{0,0,std::numeric_limits<double>::max()}}),{0},{2},o);
    run("singular_hold",CsrMatrix::from_triplets(2,2,{}),{2,3},{0,0},o);
    std::cout<<id<<" native cases\n";
    return !(cases&&matrix&&vectors&&steps);
}
