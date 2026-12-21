// Exact independent brute force for small discrete problems.
// Default: portable int64, with small coefficient bounds. Use -DSTRICT_GMP
// for large common denominators or -DSTRICT_BOOST with the project's backend.
#include "root_strict.hpp"
#include <iostream>
#include <random>
#include <string>
#include <map>
#ifdef STRICT_GMP
#include <gmpxx.h>
using N=mpz_class;
#elif defined(STRICT_BOOST)
#include <boost/multiprecision/cpp_int.hpp>
using N=boost::multiprecision::cpp_int;
#else
using N=std::int64_t;
#endif
using I=std::int64_t;
namespace st=lotsolve::root_cert::strict;
struct Plan {
    I prior=0,buy_inc=1,sell_inc=1,reg_first=0,small_amount=0,odd_amount=0,
      odd_first_lot=0,buy_first=0;
    std::uint64_t reg_count=0,odd_lots_count=0,buy_count=0,row_count=0;
};
struct Scale {
    N A=1,C=1,LI=0,MPI=0,MMI=0,U=1,etaCoef=0,lo=0,hi=0;
    std::vector<N> VI,BI,FI,price;
};
void check(bool ok) { if(!ok) throw std::runtime_error("exact proof mismatch"); }
struct SortProbe {
    bool armed=false;
    int burst=0, peak=0;
};
SortProbe* g_sort_probe=nullptr;
struct SortRecord {
    int key=0, id=0;
    SortRecord() {
        if(g_sort_probe && g_sort_probe->armed) {
            ++g_sort_probe->burst;
            if(g_sort_probe->burst>g_sort_probe->peak)
                g_sort_probe->peak=g_sort_probe->burst;
        }
    }
    SortRecord(int k,int i):key(k),id(i){}
    SortRecord(const SortRecord&)=delete;
    SortRecord& operator=(const SortRecord&)=delete;
    SortRecord(SortRecord&& o) noexcept:key(o.key),id(o.id){}
    SortRecord& operator=(SortRecord&& o) noexcept {
        key=o.key; id=o.id; return *this;
    }
};
struct BinaryModel {
    int n=0;
    Scale s;
    std::vector<Plan> plans;
    std::vector<std::vector<I>> domains;
    std::vector<I> price,alpha;
    std::vector<N> lin,quad;
    N zero=0;
};
struct BinaryFit {
    bool ok=false;
    N opt=0,worst=0,G=0;
    std::vector<I> best_q,worst_q;
};
BinaryModel make_binary(const std::vector<I>& price,const std::vector<I>& alpha,
                        I LI,I MPI,I MMI,I lo,I hi) {
    BinaryModel m;
    m.n=int(price.size());
    m.price=price; m.alpha=alpha;
    auto& s=m.s;
    s.A=1;s.C=1;s.LI=LI;s.MPI=MPI;s.MMI=MMI;s.U=1;s.etaCoef=0;
    s.lo=lo;s.hi=hi;
    s.VI={N(0)}; s.FI={N(1)};
    s.BI.assign(m.n,N(1));
    s.price.resize(m.n);
    m.plans.resize(m.n);
    m.domains.resize(m.n);
    m.lin.resize(m.n);
    m.quad.assign(m.n,N(0));
    for(int i=0;i<m.n;i++) {
        s.price[i]=price[i];
        auto& p=m.plans[i];
        p.prior=0; p.buy_inc=1; p.buy_first=1; p.buy_count=1; p.row_count=2;
        m.domains[i]={0,1};
        m.lin[i]=N(alpha[i])-N(MPI)+N(MMI);
    }
    m.zero=N(MPI)*N(hi)-N(MMI)*N(lo);
    return m;
}
BinaryFit fit_binary(const BinaryModel& m) {
    BinaryFit out;
    int n=m.n;
    int sumP=0;
    for(int i=0;i<n;i++) sumP+=int(m.price[i]);
    std::vector<std::vector<char>> can(n+1,std::vector<char>(sumP+1,0));
    std::vector<std::vector<N>> hiV(n+1,std::vector<N>(sumP+1)),
                                 loV(n+1,std::vector<N>(sumP+1));
    can[0][0]=1;
    for(int i=0;i<n;i++) {
        const N val=N(m.alpha[i])*N(m.price[i]);
        const int p=int(m.price[i]);
        for(int cash=0;cash<=sumP;cash++) if(can[i][cash]) {
            for(int take=0;take<=1;take++) {
                int nc=cash+take*p;
                if(nc>sumP) continue;
                N hv=hiV[i][cash]+(take?val:N(0));
                N lv=loV[i][cash]+(take?val:N(0));
                if(!can[i+1][nc]) {
                    can[i+1][nc]=1; hiV[i+1][nc]=hv; loV[i+1][nc]=lv;
                } else {
                    if(hv>hiV[i+1][nc]) hiV[i+1][nc]=hv;
                    if(lv<loV[i+1][nc]) loV[i+1][nc]=lv;
                }
            }
        }
    }
    int optCash=0,worstCash=0;
    for(int cash=0;cash<=sumP;cash++) if(can[n][cash] &&
        N(cash)>=m.s.lo && N(cash)<=m.s.hi) {
        N risk=m.s.LI*N(cash)*N(cash);
        N hiObj=hiV[n][cash]-risk;
        N loObj=loV[n][cash]-risk;
        if(!out.ok || hiObj>out.opt) {out.opt=hiObj;optCash=cash;}
        if(!out.ok || loObj<out.worst) {out.worst=loObj;worstCash=cash;}
        out.ok=true;
    }
    check(out.ok);
    auto recon=[&](int cash,bool takeMax)->std::vector<I> {
        std::vector<I> q(n,0);
        N target=takeMax?hiV[n][cash]:loV[n][cash];
        for(int i=n-1;i>=0;i--) {
            const N val=N(m.alpha[i])*N(m.price[i]);
            const int p=int(m.price[i]);
            bool took=false;
            if(cash>=p && can[i][cash-p]) {
                N prev=takeMax?hiV[i][cash-p]:loV[i][cash-p];
                if(prev+val==target) {
                    q[i]=1; cash-=p; target=prev; took=true;
                }
            }
            if(!took) {
                check(can[i][cash]);
                N prev=takeMax?hiV[i][cash]:loV[i][cash];
                check(prev==target);
                target=prev;
            }
        }
        check(cash==0 && target==0);
        return q;
    };
    out.best_q=recon(optCash,true);
    out.worst_q=recon(worstCash,false);
    out.G=m.zero;
    for(int i=0;i<n;i++) {
        bool any=false; N mx=0;
        for(I q:m.domains[i]) {
            N cash=N(m.price[i])*q;
            N score=m.lin[i]*cash;
            if(!any || score>mx) {mx=score;any=true;}
        }
        out.G+=mx;
    }
    return out;
}
void test_box_pilot() {
    auto fee=[](std::size_t,int,I)->N {return N(0);};
    // LP-fractional 18-row binary knapsack with exact budget and PSD risk.
    std::vector<I> price,alpha;
    for(int i=0;i<9;i++) {price.push_back(2);alpha.push_back(10);}
    price.push_back(2);alpha.push_back(9);
    price.push_back(1);alpha.push_back(8);
    for(int i=0;i<7;i++) {price.push_back(1);alpha.push_back(1);}
    auto m=make_binary(price,alpha,1,1,1,19,19);
    auto fit=fit_binary(m);
    check(fit.ok && fit.worst<fit.opt && fit.G>fit.opt);
    auto verify=[&](const BinaryModel& bm,const BinaryFit& ft,
                    const st::Stats& stats,const N& J) {
        if(stats.better_q.empty()) return;
        check(int(stats.better_q.size())==bm.n);
        I cash=0; N linear=0;
        for(int i=0;i<bm.n;i++) {
            I q=stats.better_q[i];
            check(q==0 || q==1);
            cash+=q*bm.price[i];
            linear+=N(bm.alpha[i])*N(bm.price[i])*q;
        }
        check(N(cash)>=bm.s.lo && N(cash)<=bm.s.hi);
        N obj=linear-bm.s.LI*N(cash)*N(cash);
        check(obj>J && obj<=ft.opt);
        if(std::string(stats.method)=="residual") check(obj==ft.opt);
    };
    constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    N raw=0,upper=0; st::Stats stats;
    bool done=st::certify(m.s,fit.worst_q,m.plans,m.zero,m.lin,m.quad,
        fit.worst,fee,[]{return false;},raw,upper,stats,32,true);
    if constexpr(pilot) {
        check(done && raw==fit.G && upper==fit.opt &&
              std::string(stats.method)=="residual");
        check(stats.active==std::size_t(m.n) && stats.nodes>=1 && stats.nodes<=32);
        check(!stats.better_q.empty());
        verify(m,fit,stats,fit.worst);
        {
            I cash=0; N linear=0;
            for(int i=0;i<m.n;i++) {
                cash+=stats.better_q[i]*m.price[i];
                linear+=N(m.alpha[i])*N(m.price[i])*stats.better_q[i];
            }
            check(linear-m.s.LI*N(cash)*N(cash)==fit.opt);
        }
        done=st::certify(m.s,fit.best_q,m.plans,m.zero,m.lin,m.quad,
            fit.opt,fee,[]{return false;},raw,upper,stats,32,true);
        check(done && raw==fit.G && upper==fit.opt &&
              stats.better_q.empty() && std::string(stats.method)=="residual");
    } else {
        // Fixed-width and unknown types keep the unchanged fallback: the
        // 18-row fixture is not exhausted within 32 nodes.
        check(done && raw==fit.G && fit.opt<upper && upper<=fit.G);
        check(stats.active==std::size_t(m.n));
        check(stats.nodes==32);
        check(std::string(stats.method)!="residual");
        verify(m,fit,stats,fit.worst);
        done=st::certify(m.s,fit.best_q,m.plans,m.zero,m.lin,m.quad,
            fit.opt,fee,[]{return false;},raw,upper,stats,32,true);
        check(done && raw==fit.G && fit.opt<=upper && upper<=fit.G);
        check(stats.nodes==32);
        check(stats.better_q.empty());
        check(std::string(stats.method)!="residual");
    }
    // Limited node budgets leave the prior certified bound intact.
    for(int lim:{0,1,2}) {
        done=st::certify(m.s,fit.worst_q,m.plans,m.zero,m.lin,m.quad,
            fit.worst,fee,[]{return false;},raw,upper,stats,lim,true);
        check(done && raw==fit.G && fit.opt<=upper && upper<=fit.G);
        check(stats.nodes<=std::uint64_t(lim));
        verify(m,fit,stats,fit.worst);
    }
    // Interruption safety, including during pilot precomputation.
    for(int budget:{0,1,5,25}) {
        int ticks=0;
        done=st::certify(m.s,fit.worst_q,m.plans,m.zero,m.lin,m.quad,
            fit.worst,fee,[&]{return ++ticks>budget;},raw,upper,stats,32,true);
        if(done) {
            check(raw==fit.G && fit.opt<=upper && upper<=fit.G);
            verify(m,fit,stats,fit.worst);
        }
    }
    // Signed budget interval with nonzero risk, checked by independent DP.
    std::vector<I> price2(18,1),alpha2(18);
    for(int i=0;i<18;i++) alpha2[i]=2+(i*5)%11;
    auto m2=make_binary(price2,alpha2,1,2,1,-5,12);
    auto fit2=fit_binary(m2);
    check(fit2.ok && fit2.worst<fit2.opt && fit2.G>fit2.opt);
    N raw2=0,upper2=0; st::Stats stats2;
    done=st::certify(m2.s,fit2.worst_q,m2.plans,m2.zero,m2.lin,m2.quad,
        fit2.worst,fee,[]{return false;},raw2,upper2,stats2,4096,true);
    if constexpr(pilot) {
        check(done && raw2==fit2.G && upper2==fit2.opt &&
              std::string(stats2.method)=="residual");
        check(stats2.active==std::size_t(m2.n));
        check(!stats2.better_q.empty());
        verify(m2,fit2,stats2,fit2.worst);
    } else {
        check(done && raw2==fit2.G && fit2.opt<=upper2 && upper2<=fit2.G);
        check(stats2.active==std::size_t(m2.n));
        check(stats2.nodes>=1 && stats2.nodes<=4096);
        verify(m2,fit2,stats2,fit2.worst);
    }
}
void test_dense_pilot_range() {
    constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr(!pilot) {
        // Fixed-width callers keep the safe old route: the pilot declines
        // even the newly eligible row shapes and leaves all state untouched.
        Scale s;
        s.A=1; s.C=1; s.LI=0; s.MPI=0; s.MMI=0; s.U=1; s.etaCoef=0;
        s.lo=0; s.hi=0;
        std::vector<st::Active<N>> rows(8);
        for(int u=0;u<8;++u) {
            rows[u].id=std::size_t(u);
            st::Choice<N> c0,c1;
            c0.amount=N(0); c0.loss=N(0); c0.shares=0;
            c1.amount=N(1); c1.loss=N(0); c1.shares=1;
            rows[u].choices.push_back(std::move(c0));
            rows[u].choices.push_back(std::move(c1));
        }
        std::vector<N> cross(8,N(0)), gram(64,N(0));
        std::vector<I> inc(8,0);
        N raw=N(10), upper=N(7), threshold=N(5);
        st::Stats stats;
        bool owned=st::box_pilot(s,inc,rows,N(0),N(0),cross,gram,raw,
            upper,threshold,stats,16,true,[]{return false;});
        check(!owned && upper==N(7) && threshold==N(5));
        check(stats.nodes==0 && std::string(stats.method)=="root" &&
              stats.better_q.empty());
        return;
    } else {
    // Newly eligible lower row count (8 < old 17), exact brute-force oracle
    // with a signed budget interval, rational budget price and PSD risk.
    const int rLo=8;
    Scale sLo;
    sLo.A=1; sLo.C=1; sLo.LI=1; sLo.MPI=2; sLo.MMI=1;
    sLo.U=1; sLo.etaCoef=0; sLo.lo=7; sLo.hi=9;
    std::vector<st::Active<N>> rowsLo(rLo);
    for(int u=0;u<rLo;++u) {
        rowsLo[u].id=std::size_t(u);
        for(int a=0;a<=3;++a) {
            st::Choice<N> c;
            c.amount=N(a);
            c.loss=N(3+((u*5+a*7)%13));
            c.shares=a;
            rowsLo[u].choices.push_back(std::move(c));
        }
    }
    std::vector<N> crossLo(rLo,N(0)), gramLo(rLo*rLo,N(0));
    for(int u=0;u<rLo;++u) gramLo[u*rLo+u]=N(1+(u%3));
    auto evalLower=[&](const std::vector<I>& sel)->N {
        I money=0;
        N loss=0;
        for(int u=0;u<rLo;++u) {
            check(sel[u]>=0 && sel[u]<=3);
            money+=sel[u];
            for(const auto& c:rowsLo[u].choices)
                if(c.amount==N(sel[u])) loss+=c.loss;
        }
        if(money<sLo.lo || money>sLo.hi) return N(-1);
        N base=(sLo.MPI*(sLo.hi-N(money))+
                sLo.MMI*(N(money)-sLo.lo))*sLo.C;
        N risk=0;
        for(int u=0;u<rLo;++u) {
            N m=N(sel[u]);
            risk+=gramLo[u*rLo+u]*m*m;
        }
        return base+loss+sLo.LI*risk;
    };
    N oracleLo=-1;
    std::vector<I> cur(rLo,0);
    auto brute=[&](auto&& self,int u)->void {
        if(u==rLo) {
            N val=evalLower(cur);
            if(val>=0 && (oracleLo<0 || val<oracleLo)) oracleLo=val;
            return;
        }
        for(I a=0;a<=3;++a) {
            cur[u]=a;
            self(self,u+1);
        }
    };
    brute(brute,0);
    check(oracleLo>0);
    std::vector<I> incLo(rLo,0);
    {
        N raw=N(10000), upper=N(7777), threshold=N(1000);
        st::Stats stats;
        bool owned=st::box_pilot(sLo,incLo,rowsLo,N(0),N(0),crossLo,
            gramLo,raw,upper,threshold,stats,4096,true,
            []{return false;});
        check(owned && threshold==oracleLo && upper==raw-oracleLo);
        check(std::string(stats.method)=="residual");
        check(stats.nodes>=1 && stats.nodes<=4096);
        check(int(stats.better_q.size())==rLo);
        check(evalLower(stats.better_q)==oracleLo);
        // improve=false remains inapplicable.
        N rawOff=N(10000), upperOff=N(7777), thresholdOff=N(1000);
        st::Stats statsOff;
        bool ownedOff=st::box_pilot(sLo,incLo,rowsLo,N(0),N(0),
            crossLo,gramLo,rawOff,upperOff,thresholdOff,statsOff,4096,
            false,[]{return false;});
        check(!ownedOff && upperOff==N(7777) && thresholdOff==N(1000));
        check(statsOff.nodes==0 && statsOff.better_q.empty());
    }
    // Tiny work caps and interruption on the new lower shape preserve the
    // prior bound/method; any retained challenger is exact and feasible.
    for(std::uint64_t lim:{0ULL,1ULL}) {
        N raw=N(10000), upper=N(7777), threshold=N(1000);
        st::Stats stats;
        bool owned=st::box_pilot(sLo,incLo,rowsLo,N(0),N(0),crossLo,
            gramLo,raw,upper,threshold,stats,lim,true,
            []{return false;});
        check(owned && upper==N(7777));
        check(std::string(stats.method)=="root");
        check(stats.nodes<=lim);
        if(!stats.better_q.empty()) {
            N val=evalLower(stats.better_q);
            check(val>=oracleLo && val<1000 && val<=threshold);
        }
        if(lim==0) check(stats.nodes==0);
    }
    {
        N raw=N(10000), upper=N(7777), threshold=N(1000);
        st::Stats stats;
        auto stop_after_challenger=[&](){ return !stats.better_q.empty(); };
        bool owned=st::box_pilot(sLo,incLo,rowsLo,N(0),N(0),crossLo,
            gramLo,raw,upper,threshold,stats,4096,true,
            stop_after_challenger);
        check(owned && upper==N(7777));
        check(std::string(stats.method)=="root");
        check(!stats.better_q.empty());
        N val=evalLower(stats.better_q);
        check(val>=oracleLo && val<1000 && val<=threshold);
    }
    // Newly eligible upper row count (48 > old 32): binary rows with coupled
    // risk (risk=(W-24)^2) and an exact DP oracle over the selected count W.
    const int rHi=48;
    const I K=24, LIhi=4, loHi=20, hiHi=28;
    Scale sHi;
    sHi.A=1; sHi.C=1; sHi.LI=LIhi; sHi.MPI=0; sHi.MMI=0;
    sHi.U=1; sHi.etaCoef=0; sHi.lo=loHi; sHi.hi=hiHi;
    std::vector<st::Active<N>> rowsHi(rHi);
    for(int u=0;u<rHi;++u) {
        rowsHi[u].id=std::size_t(u);
        st::Choice<N> c0,c1;
        c0.amount=N(0); c0.loss=N(u+1); c0.shares=0;
        c1.amount=N(1); c1.loss=N(0); c1.shares=1;
        rowsHi[u].choices.push_back(std::move(c0));
        rowsHi[u].choices.push_back(std::move(c1));
    }
    std::vector<N> crossHi(rHi,N(-2*K)), gramHi(rHi*rHi,N(0));
    for(int u=0;u<rHi;++u) {
        gramHi[u*rHi+u]=N(1);
        for(int v=0;v<u;++v) gramHi[u*rHi+v]=N(2);
    }
    const N fixedRiskHi=N(K)*N(K);
    auto evalUpper=[&](const std::vector<I>& sel)->N {
        I W=0;
        N loss=0;
        for(int u=0;u<rHi;++u) {
            check(sel[u]==0 || sel[u]==1);
            W+=sel[u];
            if(sel[u]==0) loss+=N(u+1);
        }
        if(W<loHi || W>hiHi) return N(-1);
        N risk=fixedRiskHi;
        for(int u=0;u<rHi;++u) {
            if(sel[u]==0) continue;
            N term=crossHi[u]+gramHi[u*rHi+u]*N(sel[u]);
            for(int v=0;v<u;++v)
                if(sel[v]) term+=gramHi[u*rHi+v]*N(sel[v]);
            risk+=N(sel[u])*term;
        }
        check(risk>=0);
        return loss+sHi.LI*risk;
    };
    const N BAD(-1);
    std::vector<N> dp(rHi+1,BAD), ndp(rHi+1,BAD);
    dp[0]=N(0);
    for(int u=0;u<rHi;++u) {
        std::fill(ndp.begin(),ndp.end(),BAD);
        for(int w=0;w<=u;++w) {
            if(dp[w]==BAD) continue;
            N keep0=dp[w]+N(u+1);
            if(ndp[w]==BAD || keep0<ndp[w]) ndp[w]=keep0;
            N keep1=dp[w];
            if(ndp[w+1]==BAD || keep1<ndp[w+1]) ndp[w+1]=keep1;
        }
        dp.swap(ndp);
    }
    N oracleHi=BAD;
    int optW=-1, optCount=0;
    for(int W=loHi;W<=hiHi;++W) {
        if(dp[W]==BAD) continue;
        N risk=N(W-K)*N(W-K);
        N total=dp[W]+N(LIhi)*risk;
        if(oracleHi==BAD || total<oracleHi) {
            oracleHi=total;
            optW=W;
            optCount=1;
        } else if(total==oracleHi) {
            ++optCount;
        }
    }
    check(oracleHi==N(267) && optW==27 && optCount==1);
    std::vector<I> incHi(rHi,0);
    {
        N raw=N(10000), upper=N(9000), threshold=N(1000);
        st::Stats stats;
        bool owned=st::box_pilot(sHi,incHi,rowsHi,N(0),fixedRiskHi,
            crossHi,gramHi,raw,upper,threshold,stats,65536,true,
            []{return false;});
        check(owned && threshold==oracleHi && upper==raw-oracleHi);
        check(std::string(stats.method)=="residual");
        check(stats.nodes>=1 && stats.nodes<=65536);
        check(int(stats.better_q.size())==rHi);
        check(evalUpper(stats.better_q)==oracleHi);
        // A one-node cap on the upper shape must not change the prior bound.
        N rawCap=N(10000), upperCap=N(9000), thresholdCap=N(1000);
        st::Stats statsCap;
        bool ownedCap=st::box_pilot(sHi,incHi,rowsHi,N(0),fixedRiskHi,
            crossHi,gramHi,rawCap,upperCap,thresholdCap,statsCap,1,true,
            []{return false;});
        check(ownedCap && upperCap==N(9000));
        check(std::string(statsCap.method)=="root" &&
              statsCap.nodes<=1);
        if(!statsCap.better_q.empty()) {
            N val=evalUpper(statsCap.better_q);
            check(val>=oracleHi && val<1000 && val<=thresholdCap);
        }
    }
    // Choice-count range: exactly 4096 surviving choices is accepted with a
    // forced budget-zero optimum; 4097 is declined before the dense core.
    const int rCh=16;
    auto buildChoices=[&](int lastChoices) {
        std::vector<st::Active<N>> out(rCh);
        for(int u=0;u<rCh;++u) {
            out[u].id=std::size_t(u);
            const int cnt=(u==rCh-1)?lastChoices:256;
            out[u].choices.reserve(std::size_t(cnt));
            for(int a=0;a<cnt;++a) {
                st::Choice<N> c;
                c.amount=N(a);
                c.loss=N(a+1+(u%7));
                c.shares=a;
                out[u].choices.push_back(std::move(c));
            }
        }
        return out;
    };
    Scale sCh;
    sCh.A=1; sCh.C=1; sCh.LI=0; sCh.MPI=0; sCh.MMI=0;
    sCh.U=1; sCh.etaCoef=0; sCh.lo=0; sCh.hi=0;
    std::vector<N> crossCh(rCh,N(0)), gramCh(rCh*rCh,N(0));
    std::vector<I> incCh(rCh,0);
    N oracleCh=0;
    for(int u=0;u<rCh;++u) oracleCh+=N(1+(u%7));
    {
        auto rowsCh=buildChoices(256);
        N raw=N(10000), upper=N(9000), threshold=N(1000);
        st::Stats stats;
        bool owned=st::box_pilot(sCh,incCh,rowsCh,N(0),N(0),crossCh,
            gramCh,raw,upper,threshold,stats,4096,true,
            []{return false;});
        check(owned && threshold==oracleCh && upper==raw-oracleCh);
        check(std::string(stats.method)=="residual");
        check(stats.nodes>=1 && stats.nodes<=4096);
        check(int(stats.better_q.size())==rCh);
        for(int u=0;u<rCh;++u) check(stats.better_q[u]==0);
    }
    {
        auto rowsCh=buildChoices(257);
        N raw=N(10000), upper=N(9000), threshold=N(1000);
        st::Stats stats;
        bool owned=st::box_pilot(sCh,incCh,rowsCh,N(0),N(0),crossCh,
            gramCh,raw,upper,threshold,stats,4096,true,
            []{return false;});
        check(!owned && upper==N(9000) && threshold==N(1000));
        check(stats.nodes==0 && std::string(stats.method)=="root" &&
              stats.better_q.empty());
    }
    // Row-count boundaries remain exclusive: 7 and 49 decline.
    {
        auto buildRows=[&](int r) {
            std::vector<st::Active<N>> out(r);
            for(int u=0;u<r;++u) {
                out[u].id=std::size_t(u);
                st::Choice<N> c0,c1;
                c0.amount=N(0); c0.loss=N(1); c0.shares=0;
                c1.amount=N(1); c1.loss=N(0); c1.shares=1;
                out[u].choices.push_back(std::move(c0));
                out[u].choices.push_back(std::move(c1));
            }
            return out;
        };
        for(int r:{7,49}) {
            auto rows=buildRows(r);
            std::vector<N> cross(r,N(0)), gram(r*r,N(0));
            std::vector<I> inc(r,0);
            N raw=N(10000), upper=N(9000), threshold=N(1000);
            st::Stats stats;
            bool owned=st::box_pilot(sCh,inc,rows,N(0),N(0),cross,gram,
                raw,upper,threshold,stats,4096,true,[]{return false;});
            check(!owned && upper==N(9000) && threshold==N(1000));
            check(stats.nodes==0 && std::string(stats.method)=="root" &&
                  stats.better_q.empty());
        }
    }
    }
}

void test_dense_risk_box() {
    auto fee=[](std::size_t,int,I)->N {return N(0);};
    // Coupled dense risk: 23 rows, 15 choices each, budget interval, nonuniform
    // factor exposures (so pairwise curvature is strictly positive) and a
    // risk anchor away from zero. The independent cash/exposure DP gives the
    // optimum.
    const int n=23, cnt=14, price=1;
    const I LI=2, K=150, lo=100, hi=120, MPI=1, MMI=1;
    auto special=[&](int i){ return i==0 || i==11; };
    Scale s;
    s.A=1; s.C=1; s.LI=LI; s.MPI=MPI; s.MMI=MMI; s.U=1; s.etaCoef=0;
    s.lo=lo; s.hi=hi;
    s.VI={N(K)}; s.FI={N(1)};
    s.BI.resize(n); s.price.assign(n,N(price));
    for(int i=0;i<n;++i) s.BI[i]=special(i)?N(2):N(1);
    std::vector<Plan> plans(n);
    std::vector<I> alpha(n);
    std::vector<N> lin(n), quad(n);
    for(int i=0;i<n;++i) {
        alpha[i]=22+(i%7);
        I qd=1+(i%3);
        quad[i]=N(qd);
        auto& p=plans[i];
        p.prior=0; p.buy_inc=1; p.buy_first=1;
        p.buy_count=cnt; p.row_count=cnt+1;
        lin[i]=N(alpha[i])-N(MPI)+N(MMI);
    }
    const N zero=N(MPI)*hi-N(MMI)*lo;
    const int maxc=n*cnt*price;
    const int maxExtra=2*cnt*price;
    const int E=maxExtra+1;
    const int states=(maxc+1)*E;
    N BAD=N(1);
    BAD <<= (std::numeric_limits<N>::is_bounded ? 30 : 1000);
    std::vector<N> dp(states,BAD), ndp(states,BAD);
    std::vector<std::vector<int>> chMax(n+1,std::vector<int>(states,0));
    std::vector<std::vector<int>> chMin(n+1,std::vector<int>(states,0));
    dp[0]=0;
    for(int i=0;i<n;++i) {
        std::fill(ndp.begin(),ndp.end(),BAD);
        for(int c=0;c<=maxc;++c) {
            for(int e=0;e<E;++e) {
                int idx=c*E+e;
                if(dp[idx]==BAD) continue;
                for(int q=0;q<=cnt;++q) {
                    int nc=c+q*price; if(nc>maxc) break;
                    int ne=e+(special(i)?q*price:0);
                    if(ne>=E) break;
                    N m=N(q*price);
                    N rowObj=N(alpha[i])*m-N(quad[i])*m*m;
                    N cand=dp[idx]+rowObj;
                    int nidx=nc*E+ne;
                    if(ndp[nidx]==BAD || cand>ndp[nidx]) {
                        ndp[nidx]=cand; chMax[i+1][nidx]=q;
                    }
                }
            }
        }
        dp.swap(ndp);
    }
    bool ok=false; N opt=0; int optCash=0, optExtra=0;
    for(int c=0;c<=maxc;++c) {
        if(c<lo || c>hi) continue;
        for(int e=0;e<E;++e) {
            int idx=c*E+e;
            if(dp[idx]==BAD) continue;
            N obj=dp[idx]-N(LI)*N(c+e-K)*N(c+e-K);
            if(!ok || obj>opt) {
                ok=true; opt=obj; optCash=c; optExtra=e;
            }
        }
    }
    check(ok);
    std::vector<I> bestQ(n);
    {
        int c=optCash, e=optExtra;
        for(int i=n-1;i>=0;--i) {
            int q=chMax[i+1][c*E+e];
            bestQ[i]=q;
            c-=q*price;
            if(special(i)) e-=q*price;
        }
        check(c==0 && e==0);
    }
    std::fill(dp.begin(),dp.end(),BAD); dp[0]=0;
    for(int i=0;i<n;++i) {
        std::fill(ndp.begin(),ndp.end(),BAD);
        for(int c=0;c<=maxc;++c) {
            for(int e=0;e<E;++e) {
                int idx=c*E+e;
                if(dp[idx]==BAD) continue;
                for(int q=0;q<=cnt;++q) {
                    int nc=c+q*price; if(nc>maxc) break;
                    int ne=e+(special(i)?q*price:0);
                    if(ne>=E) break;
                    N m=N(q*price);
                    N rowObj=N(alpha[i])*m-N(quad[i])*m*m;
                    N cand=dp[idx]+rowObj;
                    int nidx=nc*E+ne;
                    if(ndp[nidx]==BAD || cand<ndp[nidx]) {
                        ndp[nidx]=cand; chMin[i+1][nidx]=q;
                    }
                }
            }
        }
        dp.swap(ndp);
    }
    bool okw=false; N worst=0; int worstCash=0, worstExtra=0;
    for(int c=0;c<=maxc;++c) {
        if(c<lo || c>hi) continue;
        for(int e=0;e<E;++e) {
            int idx=c*E+e;
            if(dp[idx]==BAD) continue;
            N obj=dp[idx]-N(LI)*N(c+e-K)*N(c+e-K);
            if(!okw || obj<worst) {
                okw=true; worst=obj; worstCash=c; worstExtra=e;
            }
        }
    }
    check(okw && worst<opt);
    std::vector<I> worstQ(n);
    {
        int c=worstCash, e=worstExtra;
        for(int i=n-1;i>=0;--i) {
            int q=chMin[i+1][c*E+e];
            worstQ[i]=q;
            c-=q*price;
            if(special(i)) e-=q*price;
        }
        check(c==0 && e==0);
    }
    N G=zero;
    for(int i=0;i<n;++i) {
        bool seen=false; N rb=0;
        for(int q=0;q<=cnt;++q) {
            N m=N(q*price);
            N sc=lin[i]*m-quad[i]*m*m;
            if(!seen || sc>rb) {seen=true; rb=sc;}
        }
        G+=rb;
    }
    check(G>opt);
    auto objOf=[&](const std::vector<I>& y)->N {
        check(int(y.size())==n);
        I cash=0, exp=0;
        N obj=0;
        for(int i=0;i<n;++i) {
            check(y[i]>=0 && y[i]<=cnt);
            N m=N(y[i]*price);
            cash+=I(y[i]*price);
            exp+=(special(i)?I(2):I(1))*I(y[i]*price);
            obj+=N(alpha[i])*m-N(quad[i])*m*m;
        }
        check(cash>=lo && cash<=hi);
        return obj-N(LI)*N(exp-K)*N(exp-K);
    };
    auto verify=[&](const st::Stats& st,const N& J) {
        if(st.better_q.empty()) return;
        N obj=objOf(st.better_q);
        check(obj>J && obj<=opt);
        if(std::string(st.method)=="residual") check(obj==opt);
    };
    constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    N raw=0, upper=0; st::Stats stats;
    bool done=st::certify(s,worstQ,plans,zero,lin,quad,worst,fee,
        []{return false;},raw,upper,stats,64,true);
    if constexpr(pilot) {
        check(done && raw==G && upper==opt);
        check(std::string(stats.method)=="residual");
        check(stats.nodes>=1 && stats.nodes<=64);
        check(!stats.better_q.empty());
        verify(stats,worst);
        check(objOf(stats.better_q)==opt);
        done=st::certify(s,bestQ,plans,zero,lin,quad,opt,fee,
            []{return false;},raw,upper,stats,64,true);
        check(done && raw==G && upper==opt);
        check(stats.better_q.empty() &&
              std::string(stats.method)=="residual");
        check(stats.nodes>=1 && stats.nodes<=64);
        // Partial work cutoff inside the dense box search preserves the
        // earlier bound/method while retaining only exact improved witnesses.
        done=st::certify(s,worstQ,plans,zero,lin,quad,worst,fee,
            [&](){ return stats.nodes>0; },raw,upper,stats,64,true);
        check(done && raw==G && opt<=upper && upper<=G);
        check(std::string(stats.method)!="residual");
        verify(stats,worst);
        done=st::certify(s,worstQ,plans,zero,lin,quad,worst,fee,
            []{return false;},raw,upper,stats,0,true);
        check(done && raw==G && opt<=upper && upper<=G);
        check(std::string(stats.method)!="residual");
        check(stats.better_q.empty());
        for(int budget:{0,1,5,25}) {
            int ticks=0;
            done=st::certify(s,worstQ,plans,zero,lin,quad,worst,fee,
                [&]{return ++ticks>budget;},raw,upper,stats,64,true);
            if(done) {
                check(raw==G && opt<=upper && upper<=G);
                verify(stats,worst);
            }
        }
    } else {
        // Fixed-width integers keep the unchanged fallback path.
        check(done && raw==G && opt<=upper && upper<=G);
        check(std::string(stats.method)!="residual");
        check(stats.nodes<=64);
        verify(stats,worst);
    }
}

void test_dense_large_core() {
    auto fee=[](std::size_t,int,I)->N{return N(0);};
    const int ncore=14, nnon=90, n=ncore+nnon, cnt=18;
    const int D=150, K=14, hi=10;
    auto run_case=[&](int LI) {
        Scale s;
        s.A=1; s.C=1; s.LI=LI; s.MPI=0; s.MMI=0; s.U=1; s.etaCoef=0;
        s.lo=0; s.hi=hi;
        s.VI={N(K)}; s.FI={N(1)};
        s.BI.assign(n,N(1)); s.price.assign(n,N(1));
        std::vector<Plan> plans(n);
        std::vector<N> lin(n), quad(n);
        for(int i=0;i<n;++i) {
            auto& p=plans[i];
            p.prior=0; p.buy_inc=1; p.buy_first=1;
            if(i<ncore) {
                p.buy_count=cnt; p.row_count=cnt+1;
                lin[i]=N(2); quad[i]=N(1);
            } else {
                p.buy_count=1; p.row_count=2;
                lin[i]=N(-D); quad[i]=N(0);
            }
        }
        N BAD=N(1);
        BAD <<= (std::numeric_limits<N>::is_bounded ? 30 : 1000);
        std::vector<N> dp(hi+1,BAD), ndp(hi+1,BAD);
        dp[0]=0;
        for(int i=0;i<ncore;++i) {
            std::fill(ndp.begin(),ndp.end(),BAD);
            for(int sum=0;sum<=hi;++sum) if(dp[sum]!=BAD) {
                for(int q=0;q<=cnt;++q) {
                    int ns=sum+q; if(ns>hi) break;
                    N loss=N(q-1)*N(q-1);
                    N cand=dp[sum]+loss;
                    if(ndp[ns]==BAD || cand<ndp[ns]) ndp[ns]=cand;
                }
            }
            dp.swap(ndp);
        }
        bool ok=false; N dmin=0;
        for(int sum=0;sum<=hi;++sum) if(dp[sum]!=BAD) {
            N total=dp[sum]+N(LI)*N(sum-K)*N(sum-K);
            if(!ok || total<dmin) {ok=true; dmin=total;}
        }
        check(ok);
        const N raw=N(ncore);
        const N J=raw-(N(ncore)+N(LI)*N(K)*N(K));
        std::vector<I> q(n,0);
        auto verify=[&](const st::Stats& st,const N& upper) {
            if(st.better_q.empty()) return;
            check(int(st.better_q.size())==n);
            I sum=0;
            N loss=0;
            for(int i=0;i<n;++i) {
                I y=st.better_q[i];
                if(i<ncore) {
                    check(y>=0 && y<=cnt);
                    sum+=y;
                    N d=N(y-1);
                    loss+=d*d;
                } else {
                    check(y==0);
                }
            }
            check(sum>=0 && sum<=hi);
            N total=loss+N(LI)*N(sum-K)*N(sum-K);
            N obj=raw-total;
            check(obj>J && obj<=upper);
        };
        N rawout=0, upper=0; st::Stats stats;
        int lim=256;
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
            []{return false;},rawout,upper,stats,lim,true);
        constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
            std::numeric_limits<N>::is_integer &&
            std::numeric_limits<N>::is_signed &&
            !std::numeric_limits<N>::is_bounded;
        if constexpr(pilot) {
            check(done && rawout==raw);
            check(stats.nodes>=1 && stats.nodes<=256);
            if(LI==2) {
                check(dmin==36 && upper==raw-36);
                check(std::string(stats.method)=="residual");
                check(!stats.better_q.empty());
                verify(stats,upper);
                I sum=0; N loss=0;
                for(int i=0;i<ncore;++i) {
                    I y=stats.better_q[i];
                    sum+=y; N d=N(y-1); loss+=d*d;
                }
                check(loss+N(LI)*N(sum-K)*N(sum-K)==dmin);
            } else if(LI==10) {
                check(dmin==164 && upper==raw-150);
                check(std::string(stats.method)=="margin");
                check(!stats.better_q.empty());
                verify(stats,upper);
                I sum=0; N loss=0;
                for(int i=0;i<ncore;++i) {
                    I y=stats.better_q[i];
                    sum+=y; N d=N(y-1); loss+=d*d;
                }
                check(loss+N(LI)*N(sum-K)*N(sum-K)==dmin);
            } else {
                check(dmin>300 && upper==raw-150);
                check(std::string(stats.method)=="margin");
                check(stats.better_q.empty());
            }
        } else {
            // Fixed-width falls back to the normal large-search enumeration.
            check(done && rawout==raw);
            check(upper>=raw-dmin && upper<=raw);
            check(stats.nodes<=std::uint64_t(lim));
            check(std::string(stats.method)!="residual");
            verify(stats,upper);
        }
    };
    run_case(2);
    run_case(10);
    run_case(100);
    constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr(pilot) {
        // Partial cutoff after an exact challenger is retained: the prior
        // bound/method stay unchanged and no false residual is claimed.
        const int n=ncore+nnon;
        Scale s;
        s.A=1; s.C=1; s.LI=2; s.MPI=0; s.MMI=0; s.U=1; s.etaCoef=0;
        s.lo=0; s.hi=hi;
        s.VI={N(K)}; s.FI={N(1)};
        s.BI.assign(n,N(1)); s.price.assign(n,N(1));
        std::vector<Plan> plans(n);
        std::vector<N> lin(n), quad(n);
        for(int i=0;i<n;++i) {
            auto& p=plans[i];
            p.prior=0; p.buy_inc=1; p.buy_first=1;
            if(i<ncore) {
                p.buy_count=cnt; p.row_count=cnt+1;
                lin[i]=N(2); quad[i]=N(1);
            } else {
                p.buy_count=1; p.row_count=2;
                lin[i]=N(-D); quad[i]=N(0);
            }
        }
        const N raw=N(ncore);
        const N J=raw-(N(ncore)+N(2)*N(K)*N(K));
        std::vector<I> q(n,0);
        N rawout=0, upper=0; st::Stats stats;
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
            [&]{ return !stats.better_q.empty(); },
            rawout,upper,stats,256,true);
        check(done && rawout==raw && upper==raw);
        check(std::string(stats.method)=="root");
        check(!stats.better_q.empty());
        check(stats.nodes>=1 && stats.nodes<=256);
        I sum=0; N loss=0;
        for(int i=0;i<ncore;++i) {
            I y=stats.better_q[i];
            check(y>=0 && y<=cnt);
            sum+=y; N d=N(y-1); loss+=d*d;
        }
        check(sum>=0 && sum<=hi);
        N total=loss+N(2)*N(sum-K)*N(sum-K);
        check(raw-total>J && raw-total<=upper);
    }
}

void test_dense_large_outside() {
    constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr(!pilot) {
        return;
    } else {
    // Fourteen dense core rows with 19 states each, plus ninety binary
    // non-core rows. The special sell row has a signed cash delta -50 and a
    // nonzero factor exposure distinct from the core rows. The budget interval
    // shifts exactly onto the core optimum only after that outside deviation,
    // so the no-deviation dense proof cannot close the gap.
    const int ncore=14, nnon=90, n=ncore+nnon, cnt=18;
    const I special=ncore;
    const I K=126, LI=1, lo=125, hi=127;
    auto fee=[&](std::size_t i,int,I size)->N {
        if(int(i)==special && size>0) return N(90);
        return N(0);
    };
    Scale s;
    s.A=1; s.C=1; s.LI=LI; s.MPI=0; s.MMI=1; s.U=1; s.etaCoef=0;
    s.lo=lo; s.hi=hi;
    s.VI={N(K)}; s.FI={N(1)};
    s.BI.assign(n,N(1));
    s.BI[special]=N(2);
    s.price.assign(n,N(1));
    std::vector<Plan> plans(n);
    std::vector<N> lin(n),quad(n);
    for(int i=0;i<n;++i) {
        auto& p=plans[i];
        if(i<ncore) {
            p.prior=0; p.buy_inc=1; p.buy_first=1;
            p.buy_count=cnt; p.row_count=cnt+1;
            lin[i]=N(18); quad[i]=N(1);
        } else if(i==int(special)) {
            p.prior=50; p.reg_first=50; p.sell_inc=1;
            p.reg_count=1; p.row_count=2;
            lin[i]=N(0); quad[i]=N(0);
        } else {
            p.prior=0; p.buy_inc=1; p.buy_first=1;
            p.buy_count=1; p.row_count=2;
            lin[i]=N(-90); quad[i]=N(0);
        }
    }
    std::vector<I> q(n,0);
    for(int i=0;i<ncore;++i) q[i]=9;
    q[special]=50;

    N BAD=N(1);
    BAD <<= 1000;
    const int maxS=ncore*cnt;
    std::vector<N> coreLoss(maxS+1,BAD), ndp(maxS+1,BAD);
    coreLoss[0]=0;
    for(int i=0;i<ncore;++i) {
        std::fill(ndp.begin(),ndp.end(),BAD);
        for(int sum=0;sum<=maxS;++sum) if(coreLoss[sum]!=BAD) {
            for(int v=0;v<=cnt;++v) {
                int ns=sum+v; if(ns>maxS) break;
                N d=N(v-9);
                N cand=coreLoss[sum]+d*d;
                if(ndp[ns]==BAD || cand<ndp[ns]) ndp[ns]=cand;
            }
        }
        coreLoss.swap(ndp);
    }
    auto candidateLoss=[&](bool specialOff,bool oneBuy,int S)->N {
        if(coreLoss[S]==BAD) return BAD;
        I spec=specialOff?0:50;
        I buy=oneBuy?1:0;
        I W=spec+buy+S;
        if(W<lo || W>hi) return BAD;
        N loss=coreLoss[S];
        if(specialOff) loss+=N(90);
        if(oneBuy) loss+=N(90);
        loss+=N(W-lo);
        N exposure=N(spec)*N(2)+N(buy)+N(S)-N(K);
        loss+=N(LI)*exposure*exposure;
        return loss;
    };
    // Any two changed non-core rows lose at least 90+90=180, so the exact
    // full optimum is the minimum over zero or one non-core deviation.
    bool haveOpt=false;
    N optLoss=0;
    bool optSpecial=false;
    int optS=-1;
    for(int S=0;S<=maxS;++S) {
        for(int mode=0;mode<3;++mode) {
            N val=candidateLoss(mode==1,mode==2,S);
            if(val==BAD) continue;
            if(!haveOpt || val<optLoss) {
                haveOpt=true; optLoss=val;
                optSpecial=(mode==1); optS=(mode==1)?S:-1;
            }
        }
    }
    check(haveOpt && optLoss==N(91) && optSpecial && optS==126);
    check(N(2)*N(90)>optLoss);
    check(candidateLoss(false,false,126)>optLoss);
    check(candidateLoss(false,true,75)>optLoss);
    const N rawExpected=N(14)*N(81);
    const N optScore=rawExpected-optLoss;
    auto evaluateQ=[&](const std::vector<I>& y)->N {
        check(int(y.size())==n);
        I S=0;
        N loss=0;
        for(int i=0;i<ncore;++i) {
            check(y[i]>=0 && y[i]<=cnt);
            S+=y[i];
            N d=N(y[i]-9);
            loss+=d*d;
        }
        I spec=y[special];
        check(spec==0 || spec==50);
        if(spec==0) loss+=N(90);
        I buys=0;
        for(int i=int(special)+1;i<n;++i) {
            check(y[i]==0 || y[i]==1);
            if(y[i]) { ++buys; loss+=N(90); }
        }
        I W=spec+buys+S;
        check(W>=lo && W<=hi);
        loss+=N(W-lo);
        N exposure=N(spec)*N(2)+N(buys)+N(S)-N(K);
        loss+=N(LI)*exposure*exposure;
        return rawExpected-loss;
    };
    auto check_challenger=[&](const st::Stats& stats,const N& J,const N& upper) {
        if(stats.better_q.empty()) return;
        N obj=evaluateQ(stats.better_q);
        check(obj>J && obj<=upper);
        if(std::string(stats.method)=="residual") check(obj==upper);
    };

    // At J=opt the no-deviation dense proof leaves raw-90; exact outside
    // coverage proves the optimum loss 91 (special row sold, core sum 126).
    {
        N raw=0,upper=0;
        st::Stats stats;
        bool done=st::certify(s,q,plans,N(0),lin,quad,optScore,fee,
            []{return false;},raw,upper,stats,65536,true);
        check(done && raw==rawExpected);
        check(upper==optScore && std::string(stats.method)=="residual");
        check(stats.better_q.empty());
        check(stats.nodes>=1 && stats.nodes<=65536);
    }
    // At a lower J, the conditional dense solve admits the outside winner
    // and must expose its exact outside leg, not a stale no-dev witness.
    {
        N J=rawExpected-N(100);
        N raw=0,upper=0;
        st::Stats stats;
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
            []{return false;},raw,upper,stats,65536,true);
        check(done && raw==rawExpected && upper==optScore);
        check(std::string(stats.method)=="residual");
        check(!stats.better_q.empty());
        check(stats.better_q[special]==0);
        I sum=0;
        for(int i=0;i<ncore;++i) sum+=stats.better_q[i];
        for(int i=int(special)+1;i<n;++i)
            check(stats.better_q[i]==0);
        check(sum==126);
        N obj=evaluateQ(stats.better_q);
        check(obj==optScore && obj==upper && obj>J);
    }
    // Work caps and interruption keep the earlier certified bound and never
    // claim a false residual; a complete outside admission is still carried.
    {
        N raw=0,upper=0;
        st::Stats stats;
        bool done=st::certify(s,q,plans,N(0),lin,quad,optScore,fee,
            []{return false;},raw,upper,stats,1,true);
        check(done && raw==rawExpected);
        check(optScore<=upper && upper<=rawExpected);
        check(stats.nodes<=1 && std::string(stats.method)!="residual");
    }
    {
        N J=rawExpected-N(100);
        N raw=0,upper=0;
        st::Stats stats;
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
            [&]{return !stats.better_q.empty();},
            raw,upper,stats,65536,true);
        check(done && raw==rawExpected);
        check(optScore<=upper && upper<=rawExpected);
        check(std::string(stats.method)!="residual");
        check(!stats.better_q.empty());
        check(stats.better_q[special]==0);
        N obj=evaluateQ(stats.better_q);
        check(obj==optScore && obj<=upper && obj>J);
    }
    {
        N J=rawExpected-N(100);
        N raw=0,upper=0;
        st::Stats stats;
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
            [&]{return stats.nodes>=1;},
            raw,upper,stats,65536,true);
        check(done && raw==rawExpected);
        check(optScore<=upper && upper<=rawExpected);
        check(std::string(stats.method)!="residual");
        check_challenger(stats,J,upper);
    }
    }
}

void test_dense_large_cash_only() {
    constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr(!pilot) {
        return;
    } else {
    // Risk is active but every factor exposure is zero. The no-deviation
    // dense core can only prune by cash, leaving one cash record and no
    // tangent cuts. Row 0's zero state has loss T and is dropped; only its
    // core state 1 survives, so with fixed cash 1 the root minimum is 2 > hi.
    // Selling the special noncore share restores the budget for optimum 1000.
    const int ncore=14, nnon=90, n=ncore+nnon;
    const int special=ncore;
    auto fee=[](std::size_t,int,I)->N { return N(0); };
    Scale s;
    s.A=1; s.C=1; s.LI=1; s.MPI=0; s.MMI=0; s.U=1; s.etaCoef=0;
    s.lo=1; s.hi=1;
    s.VI={N(0)}; s.FI={N(1)};
    s.BI.assign(n,N(0)); s.price.assign(n,N(1));
    std::vector<Plan> plans(n);
    std::vector<N> lin(n),quad(n,N(0));
    for(int i=0;i<n;++i) {
        auto& p=plans[i];
        if(i<ncore) {
            p.prior=0; p.buy_inc=1; p.buy_first=1;
            p.buy_count=(i==0)?1:20;
            p.row_count=p.buy_count+1;
            lin[i]=(i==0)?N(1000):N(0);
        } else if(i==special) {
            p.prior=1; p.reg_first=1; p.sell_inc=1;
            p.reg_count=1; p.row_count=2;
            lin[i]=N(600);
        } else {
            p.prior=0; p.buy_inc=1; p.buy_first=1;
            p.buy_count=1; p.row_count=2;
            lin[i]=N(-600);
        }
    }
    std::vector<I> q(n,0);
    q[special]=1;
    const N rawExpected=N(1600);
    const N J=N(600);
    auto evaluateQ=[&](const std::vector<I>& y)->N {
        check(int(y.size())==n);
        I cash=0;
        N score=0;
        for(int i=0;i<n;++i) {
            I v=y[i];
            if(i==special) check(v==0 || v==1);
            else if(i<ncore) check(v>=0 && v<=(i==0?1:20));
            else check(v==0 || v==1);
            cash+=v;
            score+=lin[i]*N(v);
        }
        check(cash==1);
        return score;
    };
    check(evaluateQ(q)==J);
    N raw=0,upper=0;
    st::Stats stats;
    bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
        []{return false;},raw,upper,stats,65536,true);
    check(done && raw==rawExpected);
    check(upper==N(1000));
    check(!stats.better_q.empty());
    check(stats.better_q[special]==0);
    check(stats.better_q[0]==1);
    for(int i=1;i<n;++i) if(i!=special)
        check(stats.better_q[i]==0);
    N obj=evaluateQ(stats.better_q);
    check(obj==N(1000) && obj==upper && obj>J);
    }
}

void test_large_narrow_deferred_lift() {
    constexpr bool pilot=std::numeric_limits<N>::is_specialized &&
        std::numeric_limits<N>::is_integer &&
        std::numeric_limits<N>::is_signed &&
        !std::numeric_limits<N>::is_bounded;
    if constexpr(!pilot) {
        return;
    } else {
    // Four small core rows plus 256 expensive outside rows. The 17th row
    // deviation is 10, so T=20 while gap=1000; the shape is non-dense and
    // large enough to defer the full-gap lift. With unit budget the global
    // winner changes core row 0 (loss 5 < T) and must be proved by the cheap
    // narrow search without rescanning all outside rows up to gap.
    const int ncore=4, nnon=256, n=ncore+nnon;
    auto fee=[](std::size_t,int,I)->N { return N(0); };
    Scale s;
    s.A=1; s.C=1; s.LI=0; s.MPI=0; s.MMI=0; s.U=1; s.etaCoef=0;
    s.lo=1; s.hi=1;
    s.VI={N(0)}; s.FI={N(1)};
    s.BI.assign(n,N(0)); s.price.assign(n,N(1));
    std::vector<Plan> plans(n);
    std::vector<N> lin(n),quad(n,N(0));
    const I coreLoss[4]={5,6,7,8};
    for(int i=0;i<n;++i) {
        auto& p=plans[i];
        p.prior=0; p.buy_inc=1; p.buy_first=1;
        if(i<ncore) {
            p.buy_count=1; p.row_count=2;
            lin[i]=N(-coreLoss[i]);
        } else {
            p.buy_count=20; p.row_count=21;
            lin[i]=N(-10);
        }
    }
    std::vector<I> q(n,0);
    const N rawExpected=N(0), J=N(-1000), optScore=N(-5);
    auto evaluateQ=[&](const std::vector<I>& y)->N {
        check(int(y.size())==n);
        I W=0;
        N score=0;
        for(int i=0;i<n;++i) {
            I v=y[i];
            if(i<ncore) check(v==0 || v==1);
            else check(v>=0 && v<=20);
            W+=v;
            score+=lin[i]*N(v);
        }
        check(W==1);
        return score;
    };

    // Winner before T: narrow search completes and skips deferred lift.
    {
        N raw=0,upper=0;
        st::Stats stats;
        bool expired=false;
        int calls=0;
        auto stop=[&]() {
            ++calls;
            if(stats.priced>1800) expired=true;
            return expired;
        };
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
            stop,raw,upper,stats,65536,true);
        check(done && !expired && !stats.timed_out && raw==rawExpected);
        check(upper==optScore && std::string(stats.method)=="residual");
        check(!stats.better_q.empty());
        check(evaluateQ(stats.better_q)==optScore);
        check(stats.priced<1800);
        check(stats.nodes>=1 && stats.nodes<=65536);
        check(calls>0);
    }

    // No winner below T: after the complete narrow search, the deferred
    // lift resumes with cumulative counters; interruption preserves the
    // honest bound and never claims a residual certificate.
    {
        s.lo=4; s.hi=4;
        N raw=0,upper=0;
        st::Stats stats;
        bool expired=false;
        int calls=0;
        auto stop=[&]() {
            ++calls;
            if(stats.priced>1800) expired=true;
            return expired;
        };
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,fee,
            stop,raw,upper,stats,65536,true);
        check(done && raw==rawExpected);
        check(expired && stats.timed_out && calls>0);
        check(stats.nodes>=1 && stats.nodes<=65536);
        check(stats.priced>=1800 && stats.priced<=2300);
        check(std::string(stats.method)!="residual");
        check(stats.better_q.empty());
        check(upper>=N(-26) && upper<=rawExpected);
    }
    }
}

int main() {
    test_box_pilot();
    test_dense_pilot_range();
    test_dense_risk_box();
    test_dense_large_core();
    test_dense_large_outside();
    test_dense_large_cash_only();
    test_large_narrow_deferred_lift();
    std::mt19937 rng(7631);
    std::map<std::string,int> methods;
    int count=0, suboptimal=0;
    for(int sample=0;sample<4000;sample++) {
        int n=1+rng()%4, k=rng()%4;
        Scale s;
        N unit=1;
#if defined(STRICT_GMP) || defined(STRICT_BOOST)
        unit<<=int(rng()%400);
#endif
        s.LI=I(rng()%3)*unit;
        s.etaCoef=I(rng()%3)*unit;
        s.MPI=I(rng()%6)*unit;
        s.MMI=I(rng()%6)*unit;
        s.U=unit;
        std::vector<N> lin(n),quad(n),alpha(n);
        std::vector<Plan> plans(n);
        std::vector<std::vector<I>> domains(n);
        std::vector<I> coef(k);
        for(int j=0;j<k;j++) {
            coef[j]=I(rng()%5)-2;
            s.VI.push_back(I(rng()%13)-6);
        }
        for(int j=0;j<k;j++) for(int l=0;l<k;l++)
            s.FI.push_back(coef[j]*coef[l]+(l==j ? sample%2:0));
        I center=0;
        for(int i=0;i<n;i++) {
            I px=1+rng()%4;
            s.price.push_back(px);
            auto& p=plans[i];
            p.prior=I(rng()%9); p.sell_inc=2; p.reg_first=2;
            p.reg_count=p.prior/2; p.buy_inc=1+rng()%3;
            p.buy_first=p.buy_inc*(1+rng()%2); p.buy_count=rng()%6;
            if(p.prior%2) {
                p.odd_amount=1;
                p.odd_first_lot=3;
                p.odd_lots_count=p.prior/2;
                if(p.prior==1) p.small_amount=1;
            }
            if(rng()%7==0) {
                p.buy_count=p.reg_count=p.odd_lots_count=0;
                p.odd_amount=p.small_amount=0;
                domains[i].push_back(p.prior);
            } else {
                for(I t=0;t<=p.prior;t+=(p.prior%2 ? 1 : 2)) domains[i].push_back(t);
                for(I t=0;t<I(p.buy_count);t++)
                    domains[i].push_back(p.prior+p.buy_first+t*p.buy_inc);
            }
            p.row_count=domains[i].size();
            center+=p.prior*px;
            alpha[i]=(I(rng()%45)-22)*unit;
            quad[i]=I(rng()%4)*unit;
            for(int l=0;l<k;l++) s.BI.push_back(I(rng()%5)-2);
            N cross=0;
            for(int j=0;j<k;j++) for(int l=0;l<k;l++)
                cross+=s.BI[i*k+j]*s.FI[j*k+l]*s.VI[l];
            lin[i]=alpha[i]-2*s.LI*cross-s.MPI+s.MMI;
        }
        s.lo=center-I(rng()%10);s.hi=center+I(rng()%11);
        N zero=s.MPI*s.hi-s.MMI*s.lo;
        for(int j=0;j<k;j++) for(int l=0;l<k;l++)
            zero+=s.LI*s.VI[j]*s.FI[j*k+l]*s.VI[l];
        auto fee=[&](std::size_t i,int side,I size)->N {
            return std::max(I(sample%5),(size*(I(i)+1)+2)/5)+(side?size/3:0);
        };
        auto unshifted=[&](int i,I q)->N {
            I d=q-plans[i].prior;
            N m=s.price[i]*q;
            N f=d==0 ? N(0) : fee(i,d>0?0:1,std::abs(d));
            return alpha[i]*m-quad[i]*m*m-s.etaCoef*s.price[i]*std::abs(d)-f*s.U;
        };
        N G=zero;
        for(int i=0;i<n;i++) {
            N mx=0;
            bool seen=false;
            for(I q:domains[i]) {
                N val=unshifted(i,q)+(lin[i]-alpha[i])*s.price[i]*q;
                if(!seen || val>mx) {seen=true;mx=val;}
            }
            G+=mx;
        }
        N opt=0,bad=0;
        bool valid=false;
        std::vector<I> x(n),winner,worst;
        auto brute=[&](auto&& self,int i,const N& total)->void {
            if (total>s.hi) return;
            if(i<n) {
                for(I q:domains[i]) {
                    x[i]=q;
                    self(self,i+1,N(total+s.price[i]*q));
                }
                return;
            }
            if(total<s.lo) return;
            std::vector<N> g(k,0); N obj=0;
            for(int a=0;a<n;a++) {
                obj+=unshifted(a,x[a]);
                for(int l=0;l<k;l++) g[l]+=s.BI[a*k+l]*s.price[a]*x[a];
            }
            for(int j=0;j<k;j++) for(int l=0;l<k;l++)
                obj-=s.LI*g[j]*s.FI[j*k+l]*g[l];
            if(!valid || obj>opt) {opt=obj;winner=x;}
            if(!valid || obj<bad) {bad=obj;worst=x;}
            valid=true;
        };
        brute(brute,0,N(0));
        check(valid && opt<=G);
        for(int a=0;a<2;a++) {
            N J=a?bad:opt;
            const auto& q=a?worst:winner;
            N raw=0, upper=0;
            st::Stats stats;
            bool done=st::certify(s,q,plans,zero,lin,quad,J,fee,[]{return false;},
                                  raw,upper,stats);
            check(done && raw==G && opt<=upper && upper<=G);
            check((upper==J)==(J==opt));
            methods[stats.method]++;
            count++;
            if(J<opt) ++suboptimal;
            auto check_challenger = [&]() {
                if(stats.better_q.empty()) return;
                const auto& y=stats.better_q;
                std::vector<N> g(k,0);
                N money=0, obj=0;
                for(int b=0;b<n;b++) {
                    auto& row=domains[b];
                    check(std::find(row.begin(),row.end(),y[b])!=row.end());
                    money+=s.price[b]*y[b];
                    obj+=unshifted(b,y[b]);
                    for(int l=0;l<k;l++) g[l]+=s.BI[b*k+l]*s.price[b]*y[b];
                }
                for(int j=0;j<k;j++) for(int l=0;l<k;l++)
                    obj-=s.LI*g[j]*s.FI[j*k+l]*g[l];
                check(money>=s.lo && money<=s.hi && obj>J && obj<=opt);
                if(std::string(stats.method)=="residual") check(obj==opt);
            };
            done=st::certify(s,q,plans,zero,lin,quad,J,fee,[]{return false;},
                             raw,upper,stats,65536,true);
            check(done && raw==G && upper==opt);
            check(stats.better_q.empty()==(J==opt));
            check_challenger();
            for(int budget: {0,1,3,9,25}) {
                int ticks=0;
                done=st::certify(s,q,plans,zero,lin,quad,J,fee,
                    [&]{return ++ticks>budget;},raw,upper,stats,3,true);
                check_challenger();
                if(done) check(raw==G && opt<=upper && upper<=G);
            }
        }
    }
    // Large residual (>96 active rows) budget-aware exact search cases.
    auto buy_plan=[]() {
        Plan p;
        p.prior=0; p.buy_inc=1; p.buy_first=1; p.buy_count=1;
        p.row_count=2;
        return p;
    };
    auto sell_plan=[]() {
        Plan p;
        p.prior=1; p.reg_first=1; p.sell_inc=1; p.reg_count=1;
        p.row_count=2;
        return p;
    };
    auto no_fee=[](std::size_t,int,I)->N{return N(0);};
    auto validate_large=[](const std::vector<I>& y, const std::vector<I>& a,
                           I lo, I hi, I budget_slope, I budget_base, N raw)->N {
        check(y.size()==a.size());
        I w=0, loss=0;
        for(std::size_t i=0;i<a.size();++i) {
            check(y[i]>=0 && y[i]<=1);
            w+=y[i];
            loss+=a[i]*y[i];
        }
        check(w>=lo && w<=hi);
        I budget=budget_base + budget_slope*w;
        return raw - N(loss + budget);
    };
    {
        const int n=103;
        Scale s;
        s.A=1; s.C=1; s.LI=0; s.MPI=15; s.MMI=0; s.U=1;
        s.etaCoef=0; s.lo=0; s.hi=4;
        s.price.assign(n,N(1));
        std::vector<Plan> plans(n,buy_plan());
        for(int i=3;i<n;++i) {
            plans[i].buy_count=1000000;
            plans[i].row_count=1+plans[i].buy_count;
        }
        std::vector<N> lin(n), quad(n,N(0));
        std::vector<I> a(n,10);
        a[0]=0; a[1]=1; a[2]=1;
        for(int i=0;i<n;++i) lin[i]=N(-a[i]);
        std::vector<I> q(n,0);
        N raw=0, upper=0;
        st::Stats stats;
        N J(-60);
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,65536,true);
        check(done && raw==0);
        check(upper==-12 && std::string(stats.method)=="residual");
        check(!stats.better_q.empty() && stats.nodes>0);
        N obj=validate_large(stats.better_q,a,0,4,-15,60,raw);
        check(obj==-12 && obj==upper);
        // Hard-cap/improve=false must leave the earlier bound alone.
        done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,65536,false);
        check(done && raw==0 && upper==0);
        check(std::string(stats.method)=="root" && stats.better_q.empty());
        // Tiny node cap is incomplete: no residual claim, no promotion.
        done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,1,true);
        check(done && raw==0 && upper==0);
        check(std::string(stats.method)=="root" && stats.better_q.empty());
        // Expiry after the exact maxima pass, before large search finishes.
        int ticks=0;
        done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            [&]{return ++ticks>=n+3;},raw,upper,stats,65536,true);
        check(done && raw==0 && upper==0);
        check(std::string(stats.method)=="root" && stats.better_q.empty());
    }
    {
        // Restricted cutoff T<gap misses a better W=3 portfolio: never
        // claim residual optimality or tighten beyond the earlier bound.
        const int n=103;
        Scale s;
        s.A=1; s.C=1; s.LI=0; s.MPI=10; s.MMI=0; s.U=1;
        s.etaCoef=0; s.lo=0; s.hi=3;
        s.price.assign(n,N(1));
        std::vector<Plan> plans(n,buy_plan());
        std::vector<N> lin(n,N(-9)), quad(n,N(0));
        std::vector<I> q(n,0);
        N raw=0, upper=0;
        st::Stats stats;
        N J(-30);
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,65536,true);
        check(done && raw==0 && upper==-9);
        check(std::string(stats.method)=="margin" && stats.better_q.empty());
    }
    {
        // Negative cash deltas with MMI>MPI and a tie row.
        const int n=103;
        Scale s;
        s.A=1; s.C=1; s.LI=0; s.MPI=0; s.MMI=15; s.U=1;
        s.etaCoef=0; s.lo=99; s.hi=103;
        s.price.assign(n,N(1));
        std::vector<Plan> plans(n,sell_plan());
        std::vector<N> lin(n), quad(n,N(0));
        std::vector<I> a(n,10);
        a[0]=0; a[1]=1; a[2]=1;
        for(int i=0;i<n;++i) lin[i]=N(a[i]);
        std::vector<I> q(n,1);
        N raw=0, upper=0;
        st::Stats stats;
        N J(942);
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,65536,true);
        check(done && raw==1002 && upper==990);
        check(std::string(stats.method)=="residual");
        check(!stats.better_q.empty());
        I w=0, loss=0;
        for(int i=0;i<n;++i) {
            check(stats.better_q[i]==0 || stats.better_q[i]==1);
            w+=I(stats.better_q[i]);
            loss+=a[i]*(1-I(stats.better_q[i]));
        }
        check(w==99);
        N obj=raw-N(loss+15*(w-99));
        check(obj==990 && obj==upper);
    }
    {
        // Factor risk couples two core changes with one non-core deviation.
        const int n=103;
        Scale s;
        s.A=1; s.C=1; s.LI=20; s.MPI=0; s.MMI=0; s.U=1;
        s.etaCoef=0; s.lo=0; s.hi=n;
        s.price.assign(n,N(1));
        s.VI.push_back(N(3));
        s.FI.push_back(N(1));
        for(int i=0;i<n;++i) s.BI.push_back(N(1));
        std::vector<Plan> plans(n,buy_plan());
        std::vector<N> lin(n), quad(n,N(0));
        std::vector<I> a(n,10);
        a[0]=1; a[1]=1;
        for(int i=0;i<n;++i) lin[i]=N(-a[i]);
        std::vector<I> q(n,0);
        N raw=0, upper=0;
        st::Stats stats;
        N J(-180);
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,65536,true);
        check(done && raw==0 && upper==-12);
        check(std::string(stats.method)=="residual");
        check(!stats.better_q.empty());
        I w=0, loss=0;
        for(int i=0;i<n;++i) {
            check(stats.better_q[i]==0 || stats.better_q[i]==1);
            w+=I(stats.better_q[i]);
            loss+=a[i]*I(stats.better_q[i]);
        }
        N risk=N(20)*N((w-3)*(w-3));
        N obj=raw-(N(loss)+risk);
        check(w==3 && loss==12 && obj==-12 && obj==upper);
    }
    {
        // Oversized node_limit is capped on the large path. Sixteen tied
        // binary core rows give 2^16 leaves; one cheap deviation and heavy
        // rows whose loss is at least T/2 plus constant factor risk leave
        // no challenger. The prior proof must survive and nodes must stop
        // at the 65536 cap even when the caller asks for more.
        const int n=103;
        Scale s;
        s.A=1; s.C=1; s.LI=1; s.MPI=0; s.MMI=0; s.U=1;
        s.etaCoef=0; s.lo=0; s.hi=n;
        s.price.assign(n,N(1));
        s.VI.push_back(N(2));
        s.FI.push_back(N(1));
        for(int i=0;i<n;++i) s.BI.push_back(N(0));
        std::vector<Plan> plans(n);
        for(int i=0;i<n;++i) {
            auto& p=plans[i];
            p.prior=0; p.buy_inc=1; p.buy_count=1;
            p.buy_first=(i>=17 ? 2 : 1);
            p.row_count=2;
        }
        std::vector<N> lin(n,N(-1)), quad(n,N(0));
        for(int i=0;i<16;++i) lin[i]=N(0);
        std::vector<I> q(n,0);
        N raw=0, upper=0;
        st::Stats stats;
        N J(-4);
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,100000,true);
        check(done && !stats.timed_out && raw==0 && upper==0);
        check(std::string(stats.method)=="root" && stats.better_q.empty());
        check(stats.nodes<=65536);
        check(stats.nodes==65536);
    }
    {
        // Successful control beyond one sort chunk (100 devs > 64) and an
        // interrupted run that retains the exact promoted challenger while
        // leaving the earlier proof untouched.
        const int n=103;
        Scale s;
        s.A=1; s.C=1; s.LI=0; s.MPI=2; s.MMI=0; s.U=1;
        s.etaCoef=0; s.lo=0; s.hi=4;
        s.price.assign(n,N(1));
        std::vector<Plan> plans(n,buy_plan());
        std::vector<N> lin(n,N(-1)), quad(n,N(0));
        for(int i=0;i<3;++i) lin[i]=N(0);
        std::vector<I> q(n,0);
        N raw=0, upper=0;
        st::Stats stats;
        N J(-4);
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            []{return false;},raw,upper,stats,65536,true);
        check(done && raw==0 && upper==-1);
        check(std::string(stats.method)=="residual");
        check(!stats.better_q.empty());
        I w=0, loss=0;
        for(int i=0;i<n;++i) {
            check(stats.better_q[i]==0 || stats.better_q[i]==1);
            w+=I(stats.better_q[i]);
            if(i>=3) loss+=I(stats.better_q[i]);
        }
        N budget=N(2)*(N(4)-N(w));
        N obj=raw-(N(loss)+budget);
        check(w==4 && loss==1 && obj==-1 && obj==upper);
        auto stop_after_challenger=[&](){ return !stats.better_q.empty(); };
        done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            stop_after_challenger,raw,upper,stats,65536,true);
        check(done && raw==0 && upper==0);
        check(std::string(stats.method)=="root" && !stats.better_q.empty());
        I iw=0, iloss=0;
        for(int i=0;i<n;++i) {
            check(stats.better_q[i]==0 || stats.better_q[i]==1);
            iw+=I(stats.better_q[i]);
            if(i>=3) iloss+=I(stats.better_q[i]);
        }
        N ibudget=N(2)*(N(4)-N(iw));
        N iobj=raw-(N(iloss)+ibudget);
        check(iw==4 && iloss==1 && iobj==-1);
    }
    {
        // Deterministic cancellation during large-path ordering: stop is
        // armed only after scanning finishes and fires inside the dev merge
        // sort. The previous proof stays intact and no partial sort is used.
        const int n=103;
        Scale s;
        s.A=1; s.C=1; s.LI=0; s.MPI=2; s.MMI=0; s.U=1;
        s.etaCoef=0; s.lo=0; s.hi=4;
        s.price.assign(n,N(1));
        std::vector<Plan> plans(n,buy_plan());
        std::vector<N> lin(n,N(-1)), quad(n,N(0));
        for(int i=0;i<3;++i) lin[i]=N(0);
        std::vector<I> q(n,0);
        N raw=0, upper=0;
        st::Stats stats;
        N J(-4);
        int after_scan=0;
        auto cancel_in_order=[&](){
            if(stats.priced!=412) return false;
            return ++after_scan>=13;
        };
        bool done=st::certify(s,q,plans,N(0),lin,quad,J,no_fee,
            cancel_in_order,raw,upper,stats,65536,true);
        check(done && raw==0 && upper==0);
        check(std::string(stats.method)=="root" && stats.better_q.empty());
        check(after_scan>=13 && stats.nodes==0);
    }
    {
        // Behavioral sort check: default constructions are armed only after
        // input setup. A merge-buffer bulk default construction would build
        // records between stop polls; the sort must also preserve every value
        // and produce the exact total order.
        SortProbe probe;
        g_sort_probe=&probe;
        const int n=3537;
        std::vector<int> keys(n);
        for(int i=0;i<n;++i) keys[i]=i;
        std::mt19937 key_rng(73129);
        std::shuffle(keys.begin(),keys.end(),key_rng);
        std::vector<SortRecord> records;
        records.reserve(n);
        for(int i=0;i<n;++i) records.emplace_back(keys[i],i);
        probe.armed=true;
        probe.burst=0;
        probe.peak=0;
        bool sorted=st::detail::cancellable_sort(records,
            [](const SortRecord& a,const SortRecord& b){
                if(a.key!=b.key) return a.key<b.key;
                return a.id<b.id;
            },
            [&](){ probe.burst=0; return false; });
        probe.armed=false;
        g_sort_probe=nullptr;
        check(sorted && probe.peak<=64);
        check(records.size()==std::size_t(n));
        std::vector<unsigned char> seen(n,0);
        for(int i=0;i<n;++i) {
            const auto& r=records[i];
            check(r.id>=0 && r.id<n && !seen[r.id]);
            seen[r.id]=1;
            check(r.key==keys[r.id]);
            if(i) check(records[i-1].key<=r.key);
        }
    }
    std::cout<<"checks="<<count<<" suboptimal="<<suboptimal<<" interrupted_or_capped_trials="<<count*5<<'\n';
    std::cout<<"large_checks=7\n";
    for(auto& [kind,m]:methods) std::cout<<kind<<'='<<m<<'\n';
}
