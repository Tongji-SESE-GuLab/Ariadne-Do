// CUDA kernels for incoherently overlapping diffraction domains.
// The objective, gradients, solves and final covariance use binary64. Never enable
// --use_fast_math. Indices in this file are zero based.
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cusolverDn.h>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>
#include <memory>
#include <algorithm>
#include <chrono>

struct Point { double h[3], shift, q[3], pad; };
struct Site {
    double xyz[3], occ, l[6], fp, fpp;
    int element, pos, mask, adp, iso, occupancy, order, upload;
};
struct Component { int id, domain; double projection; };
struct Group { int start, end; double weight, observed, argument; };
struct Edge { int group, domain; double projection; };
static_assert(sizeof(Point)==64 && sizeof(Site)==128 && sizeof(Component)==16 && sizeof(Edge)==16 && sizeof(Group)==32);
struct Layout {
    int n, sym, elem, atoms, ng, nc, nd, p, scale_col, domain_col, raw, restraints, adjust, law, mask_col, mask_n, centric;
};
struct MaskEntry { double z[2], argument; };
struct Span { int start,end; };
struct Entry { int i,j; double value; };
struct Aux {
    const Span *spans;
    const Entry *chain;
    const double *gradient;
    const Entry *chemical;
    int entries,nz;
    double response[2], solvent[2];
};
static_assert(sizeof(Layout)==68&&sizeof(MaskEntry)==24&&sizeof(Span)==8&&sizeof(Entry)==16&&sizeof(Aux)==72);
struct Grid {
    Layout d;
    int ld, tiles;
    const Point *points;
    const double2 *forms;
    double2 *fixed;
    const MaskEntry *mask;
    double *partial_k, solvent[2];
    Group *groups;
    const Component *parts;
    const int *offset;
    const Edge *edges;
    Site *sites;
    const double *scale, *alpha;
    double2 *terms, *factors;
    double *jac, *multiplier, *partial, *output, *raw;
    double *weights, *slopes, weight_a, weight_b, response[2];
    bool freeze;
};
constexpr int BLOCK=128;
constexpr unsigned FULL=0xffffffffu;

__device__ inline double sqr(double x) { return x*x; }
__device__ inline double warp_sum(double x) {
    #pragma unroll
    for(int d=16;d;d/=2) x+=__shfl_down_sync(FULL,x,d);
    return x;
}
__device__ inline double3 reciprocal(const Site &s,const Point &p){
    return make_double3(p.q[0]*s.l[0]+p.q[1]*s.l[3]+p.q[2]*s.l[4],
                         p.q[1]*s.l[1]+p.q[2]*s.l[5],p.q[2]*s.l[2]);
}
// Pack dynamic physical values consecutively. A constrained special
// site receives the already projected coordinates and Cholesky factor.
// Fixed coordinates, type codes and derivative offsets stay resident.
__global__ void update_sites(Grid w,const double *x){
    const int i=blockIdx.x*BLOCK+threadIdx.x;
    if(i>=w.d.atoms)return;
    Site &s=w.sites[i];
    int index=s.upload;
    if(s.pos>=0){
        #pragma unroll
        for(int k=0;k<3;++k)if(s.order>1||(s.mask&(1<<k)))s.xyz[k]=x[index++];
    }
    if(s.adp>=0){
        if(s.iso){
            s.l[0]=s.l[1]=s.l[2]=x[index++];
        }else{
            #pragma unroll
            for(int k=0;k<6;++k)s.l[k]=x[index++];
        }
    }
    if(s.occupancy>=0)s.occ=x[index];
}

// One warp spans a contiguous tile of equivalent-class representatives.
// Eight warps cooperate over atoms. Store each complex amplitude once for
// the subsequent analytic differentiation of both coordinates and ADPs.
__global__ void scatter(Grid w){
    const int h=blockIdx.x*32+threadIdx.x;
    const int lane=threadIdx.y;
    __shared__ double2 sums[8][32];
    double re=0,im=0;
    if(h<w.d.n){
        for(int op=0;op<w.d.sym;++op){
            const Point pt=w.points[op*w.d.n+h];
            for(int a=lane;a<w.d.atoms;a+=8){
                const Site s=w.sites[a];
                const double3 x=reciprocal(s,pt);
                const double dw=exp(-0.5*(x.x*x.x+x.y*x.y+x.z*x.z));
                const double phase=pt.h[0]*s.xyz[0]+pt.h[1]*s.xyz[1]+pt.h[2]*s.xyz[2]+pt.shift;
                double sn,cs; sincos(phase,&sn,&cs);
                const auto form=w.forms[s.element*w.d.n+h];
                const int slot=(op*w.d.atoms+a)*w.d.n+h;
                if(w.d.centric){
                    // The complex origin phase and both anomalous terms
                    // are already included in form. Cache cos and -sin.
                    const double val=dw*cs;
                    w.terms[slot]=make_double2(val,-dw*sn);
                    re+=s.occ*form.x*val;im+=s.occ*form.y*val;
                }else{
                    const double f=form.x*dw,g=form.y*dw;
                    const double2 v=make_double2(f*cs-g*sn,f*sn+g*cs);
                    w.terms[slot]=v;
                    re+=s.occ*v.x; im+=s.occ*v.y;
                }
            }
        }
    }
    sums[lane][threadIdx.x]=make_double2(re,im);
    __syncthreads();
    if(lane==0&&h<w.d.n){
        double2 z=w.fixed[h];
        #pragma unroll
        for(int i=0;i<8;++i){
            z.x+=sums[i][threadIdx.x].x;
            z.y+=sums[i][threadIdx.x].y;
        }
        // A coherent contribution belongs inside each domain's |F|^2.
        // Keep both the immutable table and its adjoint on device.
        if(w.d.mask_n){
            const auto e=w.mask[h];
            const double t=exp(w.solvent[1]*e.argument);
            z.x+=w.solvent[0]*t*e.z[0];
            z.y+=w.solvent[0]*t*e.z[1];
            w.partial_k[h]=2.*t*(z.x*e.z[0]+z.y*e.z[1]);
        }
        w.factors[h]=z;
    }
}

// J is column major. Its extra column holds the residual, so one GEMV
// returns both J^T r and r^T r. The zero padding is set once at allocation.
__global__ void restore_weights(Grid w){
    const int i=blockIdx.x*BLOCK+threadIdx.x;
    if(i<w.d.ng)w.weights[i]=w.groups[i].weight;
}
__global__ void measure(Grid w){
    const int i=blockIdx.x*BLOCK+threadIdx.x;
    if(i>=w.d.ng)return;
    const auto g=w.groups[i];
    const int dom=w.d.domain_col;
    if(dom>=0)for(int k=1;k<w.d.nd;++k)w.jac[(dom+k-1)*w.ld+i]=0;
    double intensity=0, solvent_k=0, solvent_u=0;
    for(int j=g.start;j<g.end;++j){
        const auto c=w.parts[j];
        const double2 q=w.factors[c.id];
        const double v=c.projection*w.alpha[c.domain]*(q.x*q.x+q.y*q.y);
        intensity+=v;
        if(w.d.mask_n){
            const double dk=c.projection*w.alpha[c.domain]*w.partial_k[c.id];
            solvent_k+=dk;
            if(w.d.mask_n==2)solvent_u+=dk*w.solvent[0]*w.mask[c.id].argument;
        }
        if(dom>=0&&c.domain!=0)w.jac[(dom+c.domain-1)*w.ld+i]+=v;
    }
    const double scale=*w.scale;
    // The incoherent total belongs to one observation. Apply the physical
    // response once. Stream its adjoint into both derivative paths.
    const double power=intensity;
    double slope=1., dx=0., du=0.;
    if(w.d.law==1){
        const double s=1./(1.+w.response[0]*g.argument*power);
        const double m=sqrt(s);
        intensity*=m;
        slope=.5*m*(1.+s);
        dx=-.5*g.argument*power*power*s*m;
    }else if(w.d.law==2){
        const double e=exp(g.argument*w.response[1]);
        const double t=1.-w.response[0]*e;
        intensity*=t*t;
        slope=t*t;
        dx=-2.*power*t*e;
        du=dx*w.response[0]*g.argument;
    }
    // The square-root weights are local to each dataset and remain on
    // device for all evaluations of an inner solve. Reuse the measured
    // total, including every indexed component, for the outer update.
    if(w.freeze){
        const double P=(fmax(g.observed,0.)+2.*intensity*scale)/3.;
        w.weights[i]=g.weight==0.?0.:1./sqrt(sqr(1./g.weight)+sqr(w.weight_a*P)+w.weight_b*P);
    }
    const double weight=w.weights[i];
    if(w.d.law)w.slopes[i]=weight*slope;
    if(w.d.mask_n){
        w.jac[w.d.mask_col*w.ld+i]=solvent_k*scale*weight*slope;
        if(w.d.mask_n==2)w.jac[(w.d.mask_col+1)*w.ld+i]=solvent_u*scale*weight*slope;
    }
    if(w.d.adjust>=0){
        w.jac[w.d.adjust*w.ld+i]=dx*scale*weight;
        if(w.d.law==2)w.jac[(w.d.adjust+1)*w.ld+i]=du*scale*weight;
    }
    if(dom>=0){
        for(int k=1;k<w.d.nd;++k){
            double &z=w.jac[(dom+k-1)*w.ld+i];
            z=(z-power*w.alpha[k])*scale*weight*slope;
        }
    }
    if(w.d.scale_col>=0)w.jac[w.d.scale_col*w.ld+i]=intensity*scale*weight;
    w.jac[w.d.p*w.ld+i]=(intensity*scale-g.observed)*weight;
}
// Transpose of the sparse observation-to-component map. CSR gives a fixed
// reduction order for repeated and overlapping observations without atomics.
__global__ void adjoint_weights(Grid w){
    const int h=blockIdx.x*BLOCK+threadIdx.x;
    if(h>=w.d.n)return;
    double sum=0;
    for(int i=w.offset[h];i<w.offset[h+1];++i){
        const auto e=w.edges[i];
        sum+=e.projection*w.alpha[e.domain]*w.slopes[e.group]*w.jac[w.d.p*w.ld+e.group];
    }
    w.multiplier[h]=2.*(*w.scale)*sum;
}
struct Derivative {
    double x[10];
    __device__ inline void accumulate(const Site &s,const Point &pt,double2 z,double re,double im,const Grid &w,int id){
        double raw,angular;
        if(w.d.centric){
            const double2 f=w.forms[s.element*w.d.n+id];
            const double common=re*f.x+im*f.y;
            raw=common*z.x;
            angular=s.occ*common*z.y;
        }else{
            raw=re*z.x+im*z.y;
            angular=s.occ*(im*z.x-re*z.y);
        }
        const double m=-s.occ*raw;
        const double3 v=reciprocal(s,pt);
        x[0]+=angular*pt.h[0];x[1]+=angular*pt.h[1];x[2]+=angular*pt.h[2];
        if(s.iso){
            x[3]+=0.5*m*(v.x*v.x+v.y*v.y+v.z*v.z);
        }else if(s.order>1){
            const double h=pt.q[0], k=pt.q[1], l=pt.q[2];
            x[3]+=0.5*m*h*h;x[4]+=0.5*m*k*k;x[5]+=0.5*m*l*l;
            x[6]+=m*h*k;x[7]+=m*h*l;x[8]+=m*k*l;
        }else{
            x[3]+=m*v.x*pt.q[0]*s.l[0];
            x[4]+=m*v.y*pt.q[1]*s.l[1];
            x[5]+=m*v.z*pt.q[2]*s.l[2];
            x[6]+=m*v.x*pt.q[1];x[7]+=m*v.x*pt.q[2];x[8]+=m*v.y*pt.q[2];
        }
        x[9]+=raw;
    }
    __device__ inline void write(const Site &s,double *dst,int stride){
        int col=s.pos;
        #pragma unroll
        for(int k=0;k<3;++k)if(s.mask&(1<<k))dst[(col++)*stride]=x[k];
        if(s.adp>=0){
            int current=s.adp;
            if(s.iso)dst[current*stride]=x[3];
            else{
                #pragma unroll
                for(int k=0;k<6;++k)
                    if(s.order==1||(s.mask&(1<<(k+3))))dst[(current++)*stride]=x[k+3];
            }
        }
        if(s.occupancy>=0)dst[s.occupancy*stride]=x[9];
    }
};
template<bool Full>
__global__ void differentiate(Grid w){
    const int a=blockIdx.y;
    const int i=blockIdx.x*BLOCK+threadIdx.x;
    const Site s=w.sites[a];
    Derivative d={};
    if constexpr(Full){
        if(i>=w.d.ng)return;
        const auto g=w.groups[i];
        for(int j=g.start;j<g.end;++j){
            const auto c=w.parts[j];
            const auto f=w.factors[c.id];
            const double v=2.*(*w.scale)*c.projection*w.alpha[c.domain]*w.slopes[i];
            for(int op=0;op<w.d.sym;++op){
                d.accumulate(s,w.points[op*w.d.n+c.id],w.terms[(op*w.d.atoms+a)*w.d.n+c.id],v*f.x,v*f.y,w,c.id);
            }
        }
        d.write(s,(w.d.raw?w.raw:w.jac)+i,w.ld);
    }else{
        if(i<w.d.n){
            const double2 f=w.factors[i];
            const double v=w.multiplier[i];
            for(int op=0;op<w.d.sym;++op){
                d.accumulate(s,w.points[op*w.d.n+i],w.terms[(op*w.d.atoms+a)*w.d.n+i],v*f.x,v*f.y,w,i);
            }
        }
        __shared__ double sum[10][BLOCK/32];
        #pragma unroll
        for(int k=0;k<10;++k){
            double v=warp_sum(d.x[k]);
            if(threadIdx.x%32==0)sum[k][threadIdx.x/32]=v;
        }
        __syncthreads();
        if(threadIdx.x==0){
            #pragma unroll
            for(int k=0;k<10;++k){
                double val=0;
                #pragma unroll
                for(int j=0;j<BLOCK/32;++j)val+=sum[k][j];
                d.x[k]=val;
            }
            d.write(s,w.partial+blockIdx.x,w.tiles);
        }
    }
}
__global__ void reduce_gradient(Grid w,int local_cols){
    const int col=blockIdx.x;
    double x=0;
    for(int j=threadIdx.x;j<w.tiles;j+=BLOCK)x+=w.partial[col*w.tiles+j];
    __shared__ double sums[BLOCK/32];
    const double z=warp_sum(x);
    if(threadIdx.x%32==0)sums[threadIdx.x/32]=z;
    __syncthreads();
    if(threadIdx.x==0){
        double v=0;
        for(int j=0;j<BLOCK/32;++j)v+=sums[j];
        (w.d.raw?w.raw:w.output)[col]=v;
    }
}
// Each destination column gathers its sparse tangent with a fixed order.
// This avoids write races between a parent and its riding sites.
__global__ void chain_rule(const Span *span,const Entry *entries,const double *src,
                           double *dst,int ld,int count){
    const int row=blockIdx.x*BLOCK+threadIdx.x;
    const int col=blockIdx.y;
    if(row>=count)return;
    const auto range=span[col];
    double sum=0;
    for(int j=range.start;j<range.end;++j){
        const Entry e=entries[j];
        sum+=e.value*src[e.i*ld+row];
    }
    dst[col*ld+row]=sum;
}
__global__ void apply_chemical_gradient(Grid w,const double *g){
    const int k=blockIdx.x*BLOCK+threadIdx.x;
    if(k<w.d.p)w.output[k]+=g[k];
}
__global__ void add_rows(Grid w,const Entry *rows,int n){
    const int k=blockIdx.x*BLOCK+threadIdx.x;
    if(k<n){
        const Entry v=rows[k];
        w.jac[v.j*w.ld+w.d.ng+v.i]=v.value;
    }
}
// Only the intermediate inverse metric may use a lower precision product.
// The undamped normal matrix used for rank and uncertainty is always FP64.
__global__ void cast_metric(const double *src,float *dst,int n){
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<n)dst[i]=static_cast<float>(src[i]);
}
__global__ void lift_metric(const float *src,double *dst,int p){
    int i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i<p*p && i%p>=i/p)dst[i]=static_cast<double>(src[i]);
}
__global__ void pack_lower(const double *src,double *dst,int p){
    int row=blockDim.x*blockIdx.x+threadIdx.x,col=blockDim.y*blockIdx.y+threadIdx.y;
    if(row<p && col<=row)dst[row*(row+1)/2+col]=src[col*p+row];
}
__global__ void damp(double *h,int p,double d){
    const int i=blockIdx.x*BLOCK+threadIdx.x;
    if(i<p){double &diag=h[i*p+i];diag+=d*fmax(1.,diag);}
}

#define GPU(call) do {auto err=(call);if(err!=cudaSuccess)throw std::runtime_error(std::string(#call)+": "+cudaGetErrorString(err));}while(0)
#define BLAS(call) do {int code=(call);if(code!=0)throw std::runtime_error(std::string(#call)+" code "+std::to_string(code));}while(0)

struct Profile{
    uint64_t setup_bytes=0, upload_bytes=0, download_bytes=0, final_bytes=0;
    uint64_t evaluations=0, solves=0, waits=0, allocated=0;
    double scatter_ms=0, adjoint_ms=0, gram_ms=0, solve_ms=0, transfer_ms=0;
    int device=0, major=0, minor=0, reserved=0;
    char name[256]={};
};
// The Rust owner keeps one nonblocking stream, the BLAS handles and all
// device work arrays for the complete optimization. Initialization and
// exceptional exits release the same resources.
struct Context{
    Grid w{};
    cudaStream_t stream=nullptr;
    cublasHandle_t blas=nullptr;
    cusolverDnHandle_t solver=nullptr;
    cudaEvent_t ev[7]={};
    double *h=nullptr,*work=nullptr,*input=nullptr,*host=nullptr;
    float *low_j=nullptr,*low_h=nullptr;
    int *info=nullptr;
    size_t capacity=0;
    bool packed=false,use_mixed=false;
    char *changes=nullptr;
    size_t change_capacity=0;
    double *normal_host=nullptr;
    int lwork=0, physical_size=0;
    Profile profile{};
    std::vector<void*> buffers;
    ~Context(){
        if(stream)cudaStreamSynchronize(stream);
        if(blas)cublasDestroy(blas);
        if(solver)cusolverDnDestroy(solver);
        for(auto e:ev)if(e)cudaEventDestroy(e);
        if(host)cudaFreeHost(host);
        if(changes)cudaFreeHost(changes);
        if(normal_host)cudaFreeHost(normal_host);
        if(input)cudaFree(input);
        for(void *addr:buffers)cudaFree(addr);
        if(stream)cudaStreamDestroy(stream);
    }
    template<class T>T *allocate(size_t n){
        void *ptr=nullptr;
        const auto bytes=sizeof(T)*std::max(size_t(1),n);
        GPU(cudaMalloc(&ptr,bytes));buffers.push_back(ptr);profile.allocated+=bytes;
        return static_cast<T*>(ptr);
    }
    template<class T>T *send(const T *data,size_t n){
        auto ptr=allocate<T>(n);
        if(n)GPU(cudaMemcpyAsync(ptr,data,n*sizeof(T),cudaMemcpyHostToDevice,stream));
        profile.setup_bytes+=n*sizeof(T);
        return ptr;
    }
    void mark(int index){GPU(cudaEventRecord(ev[index],stream));}
    double interval(int i,int j){
        float ms=0;GPU(cudaEventElapsedTime(&ms,ev[i],ev[j]));return ms;
    }
    void wait(){
        GPU(cudaStreamSynchronize(stream));profile.waits++;
    }
    int site_params()const{
        if(w.d.mask_col>=0)return w.d.mask_col;
        if(w.d.adjust>=0)return w.d.adjust;
        return w.d.scale_col>=0?w.d.scale_col:(w.d.domain_col>=0?w.d.domain_col:w.d.p);
    }
    size_t batch_size()const{return size_t(physical_size+w.d.nd+1)*sizeof(double);}
    void reserve(size_t need){
        if(capacity>=need)return;
        if(capacity){
            GPU(cudaStreamSynchronize(stream));
            GPU(cudaFreeHost(host));host=nullptr;
            GPU(cudaFree(input));input=nullptr;profile.allocated-=capacity;
        }
        capacity=need;
        GPU(cudaHostAlloc((void**)&host,capacity,cudaHostAllocDefault));
        GPU(cudaMalloc((void**)&input,capacity));profile.allocated+=capacity;
        w.scale=input+physical_size;
        w.alpha=w.scale+1;
    }
    void precision(bool mixed){
        use_mixed=mixed;
        if(mixed&&!low_j){
            low_j=allocate<float>(size_t(w.ld)*w.d.p);
            low_h=allocate<float>(size_t(w.d.p)*w.d.p);
        }
    }
    void init(Layout d,bool mixed,const Point *point,const double *table,const double2 *fixed,const MaskEntry *mask,const Component *comp,const Group *groups,const Site *sites){
        GPU(cudaGetDevice(&profile.device));
        cudaDeviceProp prop{};
        GPU(cudaGetDeviceProperties(&prop,profile.device));
        std::snprintf(profile.name,sizeof(profile.name),"%s",prop.name);
        profile.major=prop.major;profile.minor=prop.minor;
        w.d=d;
        w.ld=((d.ng+d.restraints+31)/32)*32;
        w.tiles=(d.n+BLOCK-1)/BLOCK;
        GPU(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
        BLAS(cublasCreate(&blas));BLAS(cublasSetStream(blas,stream));
        BLAS(cublasSetMathMode(blas,CUBLAS_PEDANTIC_MATH));
        BLAS(cusolverDnCreate(&solver));BLAS(cusolverDnSetStream(solver,stream));
        for(auto &e:ev)GPU(cudaEventCreate(&e));
        std::vector<Point> points(size_t(d.sym)*d.n);
        std::vector<double2> forms(size_t(d.elem)*d.n);
        for(int i=0;i<d.n;++i){
            for(int q=0;q<d.sym;++q)points[q*d.n+i]=point[i*d.sym+q];
            for(int e=0;e<d.elem;++e){
                const auto *f=table+size_t(i*d.elem+e)*2;
                forms[e*d.n+i]=make_double2(f[0],f[1]);
            }
        }
        std::vector<int> offsets(d.n+1);
        for(int i=0;i<d.nc;++i)offsets[comp[i].id+1]++;
        for(int i=1;i<=d.n;++i)offsets[i]+=offsets[i-1];
        auto cursor=offsets;
        std::vector<Edge> edges(d.nc);
        for(int i=0;i<d.ng;++i)for(int j=groups[i].start;j<groups[i].end;++j)
            edges[cursor[comp[j].id]++]={i,comp[j].domain,comp[j].projection};
        w.points=send(points.data(),points.size());
        w.forms=send(forms.data(),forms.size());
        w.fixed=send(fixed,d.n);
        if(d.mask_n){
            w.mask=send(mask,d.n);
            w.partial_k=allocate<double>(d.n);
        }
        w.groups=send(groups,d.ng);
        w.weights=allocate<double>(d.ng);
        w.slopes=d.law?allocate<double>(d.ng):w.weights;
        restore_weights<<<(d.ng+BLOCK-1)/BLOCK,BLOCK,0,stream>>>(w);GPU(cudaGetLastError());
        w.parts=send(comp,d.nc);
        w.offset=send(offsets.data(),offsets.size());
        w.edges=send(edges.data(),edges.size());
        for(int i=0;i<d.atoms;++i){
            const auto &s=sites[i];
            if(s.upload!=physical_size)throw std::runtime_error("inconsistent packed atom offsets");
            if(s.pos>=0)for(int k=0;k<3;++k)if(s.order>1||(s.mask&(1<<k)))++physical_size;
            if(s.adp>=0)physical_size+=s.iso?1:6;
            if(s.occupancy>=0)++physical_size;
        }
        size_t host_size=std::max(batch_size(),sizeof(double)*(2*d.p+2));
        reserve(host_size);
        w.sites=send(sites,d.atoms);
        if(d.raw)w.raw=allocate<double>(size_t(w.ld)*d.raw);
        w.terms=allocate<double2>(size_t(d.n)*d.sym*d.atoms);
        w.factors=allocate<double2>(d.n);
        w.jac=allocate<double>(std::max(size_t(w.ld)*(d.p+1),size_t(d.p)*(d.p+1)/2));
        precision(mixed);
        GPU(cudaMemsetAsync(w.jac,0,sizeof(double)*w.ld*(d.p+1),stream));
        w.multiplier=allocate<double>(d.n);
        w.partial=allocate<double>(size_t(w.tiles)*(d.raw?d.raw:d.p));
        w.output=allocate<double>(2*d.p+2);
        info=reinterpret_cast<int*>(w.output+2*d.p+1);
        h=allocate<double>(size_t(d.p)*d.p);
        GPU(cudaHostAlloc((void**)&normal_host,size_t(d.p)*(d.p+1)/2*sizeof(double),cudaHostAllocDefault));
        BLAS(cusolverDnDpotrf_bufferSize(solver,CUBLAS_FILL_MODE_LOWER,d.p,h,d.p,&lwork));
        work=allocate<double>(lwork);
        wait();
    }
    void reset(bool mixed,const Group *groups,const Site *sites,const double2 *fixed){
        Profile fresh{};
        fresh.device=profile.device;fresh.major=profile.major;fresh.minor=profile.minor;
        fresh.allocated=profile.allocated;
        std::memcpy(fresh.name,profile.name,sizeof(profile.name));
        profile=fresh;
        precision(mixed);
        // The last evaluation completed on this stream. Stage only the tables
        // that changed. Never borrow Rust slices across the return to Rust.
        const size_t need=(groups?sizeof(Group)*w.d.ng:0)+(sites?sizeof(Site)*w.d.atoms:0)+(fixed?sizeof(double2)*w.d.n:0);
        if(need>change_capacity){
            if(changes){GPU(cudaFreeHost(changes));changes=nullptr;}
            GPU(cudaHostAlloc((void**)&changes,need,cudaHostAllocDefault));
            change_capacity=need;
        }
        auto update=[&](auto *dst,const auto *src,size_t n){
            if(!src||n==0)return;
            auto ptr=changes+profile.setup_bytes;
            std::memcpy(ptr,src,n);
            GPU(cudaMemcpyAsync(dst,ptr,n,cudaMemcpyHostToDevice,stream));
            profile.setup_bytes+=n;
        };
        update(w.groups,groups,sizeof(Group)*w.d.ng);
        update(w.sites,sites,sizeof(Site)*w.d.atoms);
        update(w.fixed,fixed,sizeof(double2)*w.d.n);
        w.freeze=false;
        restore_weights<<<(w.d.ng+BLOCK-1)/BLOCK,BLOCK,0,stream>>>(w);GPU(cudaGetLastError());
        packed=false;
        // Packed output temporarily used the front of the Jacobian buffer.
        // Clear all padding before a new problem is solved.
        GPU(cudaMemsetAsync(w.jac,0,sizeof(double)*w.ld*(w.d.p+1),stream));
    }
    void evaluate(const Site *sites,double scale,const double *fractions,const Aux &aux,int mode,double damping,double *gradient,double *objective,double *inv_gradient){
        const auto local=site_params();
        const size_t spans=w.d.raw?local*sizeof(Span):0;
        const size_t chain=aux.entries*sizeof(Entry);
        const size_t grad=w.d.restraints?w.d.p*sizeof(double):0;
        const size_t chemical=aux.nz*sizeof(Entry);
        const size_t total=batch_size()+spans+chain+grad+chemical;
        reserve(total);
        auto pack=[&](size_t off,const void *buf,size_t n){
            if(n)std::memcpy((char*)host+off,buf,n);
            return (char*)input+off;
        };
        const Span *ranges=(Span*)pack(batch_size(),aux.spans,spans);
        const Entry *links=(Entry*)pack(batch_size()+spans,aux.chain,chain);
        const double *pseudo=(double*)pack(batch_size()+spans+chain,aux.gradient,grad);
        const Entry *extra=(Entry*)pack(batch_size()+spans+chain+grad,aux.chemical,chemical);
        const auto d=w.d;
        for(int i=0;i<d.atoms;++i){
            const Site &s=sites[i];
            int index=s.upload;
            if(s.pos>=0)for(int k=0;k<3;++k)if(s.order>1||(s.mask&(1<<k)))host[index++]=s.xyz[k];
            if(s.adp>=0){
                const int count=s.iso?1:6;
                std::memcpy(host+index,s.l,sizeof(double)*count);
                index+=count;
            }
            if(s.occupancy>=0)host[index]=s.occ;
        }
        w.response[0]=aux.response[0];w.response[1]=aux.response[1];
        w.solvent[0]=aux.solvent[0];w.solvent[1]=aux.solvent[1];
        double *dynamic=host+physical_size;
        dynamic[0]=scale;
        std::memcpy(dynamic+1,fractions,sizeof(double)*d.nd);
        mark(0);
        GPU(cudaMemcpyAsync(input,host,total,cudaMemcpyHostToDevice,stream));
        profile.upload_bytes+=total;
        mark(1);
        if(packed){
            GPU(cudaMemsetAsync(w.jac,0,sizeof(double)*w.ld*(d.p+1),stream));
            packed=false;
        }
        if(d.atoms)update_sites<<<(d.atoms+BLOCK-1)/BLOCK,BLOCK,0,stream>>>(w,input);
        scatter<<<(d.n+31)/32,dim3(32,8),0,stream>>>(w);
        measure<<<(d.ng+BLOCK-1)/BLOCK,BLOCK,0,stream>>>(w);
        w.freeze=false;
        GPU(cudaGetLastError());
        mark(2);
        int first=0;
        const double one=1.,zero=0.;
        if(mode==0){
            first=site_params();
            if(d.atoms){
                adjoint_weights<<<w.tiles,BLOCK,0,stream>>>(w);
                differentiate<false><<<dim3(w.tiles,d.atoms),BLOCK,0,stream>>>(w);
                const int width=d.raw?d.raw:first;
                if(width)reduce_gradient<<<width,BLOCK,0,stream>>>(w,width);
                if(d.raw&&local)chain_rule<<<dim3(1,local),BLOCK,0,stream>>>(ranges,links,w.raw,w.output,1,1);
            }
        }else if(d.atoms){
            differentiate<true><<<dim3((d.ng+BLOCK-1)/BLOCK,d.atoms),BLOCK,0,stream>>>(w);
            if(d.raw&&local)chain_rule<<<dim3((d.ng+BLOCK-1)/BLOCK,local),BLOCK,0,stream>>>(ranges,links,w.raw,w.jac,w.ld,d.ng);
        }
        GPU(cudaGetLastError());
        BLAS(cublasDgemv(blas,CUBLAS_OP_T,w.ld,d.p+1-first,&one,w.jac+first*w.ld,w.ld,w.jac+d.p*w.ld,1,&zero,w.output+first,1));
        if(grad)apply_chemical_gradient<<<(d.p+BLOCK-1)/BLOCK,BLOCK,0,stream>>>(w,pseudo);
        if(mode!=0&&d.restraints){
            // The final spectrum uses diffraction alone first. Rust augments
            // its packed FP64 matrix for a separate chemically supported rank.
            GPU(cudaMemset2DAsync(w.jac+d.ng,w.ld*sizeof(double),0,d.restraints*sizeof(double),d.p,stream));
            if(aux.nz)add_rows<<<(aux.nz+BLOCK-1)/BLOCK,BLOCK,0,stream>>>(w,extra,aux.nz);
        }
        GPU(cudaGetLastError());
        mark(3);
        if(mode!=0){
            if(mode==1 && use_mixed){
                const float one32=1.f,zero32=0.f;
                cast_metric<<<(d.p*w.ld+255)/256,256,0,stream>>>(w.jac,low_j,d.p*w.ld);
                BLAS(cublasSsyrk(blas,CUBLAS_FILL_MODE_LOWER,CUBLAS_OP_T,d.p,w.ld,&one32,low_j,w.ld,&zero32,low_h,d.p));
                lift_metric<<<(d.p*d.p+255)/256,256,0,stream>>>(low_h,h,d.p);
                GPU(cudaGetLastError());
            }else{
                BLAS(cublasDsyrk(blas,CUBLAS_FILL_MODE_LOWER,CUBLAS_OP_T,d.p,w.ld,&one,w.jac,w.ld,&zero,h,d.p));
            }
            if(mode==1){
                damp<<<(d.p+BLOCK-1)/BLOCK,BLOCK,0,stream>>>(h,d.p,damping);
                GPU(cudaGetLastError());
                BLAS(cusolverDnDpotrf(solver,CUBLAS_FILL_MODE_LOWER,d.p,h,d.p,work,lwork,info));
            }
        }
        mark(4);
        // Send the gradient and its inverse-metric image together. The host
        // can now apply both L-BFGS recursions without another stream wait.
        if(mode!=2){
            double *z=w.output+d.p+1;
            BLAS(cublasDcopy(blas,d.p,w.output,1,z,1));
            triangular(z);
        }
        mark(5);
        const size_t out_bytes=sizeof(double)*((mode==2?d.p:2*d.p)+1)+(mode==1?sizeof(int):0);
        GPU(cudaMemcpyAsync(host,w.output,out_bytes,cudaMemcpyDeviceToHost,stream));
        profile.download_bytes+=out_bytes;
        if(mode==2){
            // A single host wait now returns both the final objective and the
            // packed information matrix. The full Jacobian stays resident.
            const int p=d.p;
            const size_t bytes=size_t(p)*(p+1)/2*sizeof(double);
            pack_lower<<<dim3((p+31)/32,(p+7)/8),dim3(32,8),0,stream>>>(h,w.jac,p);
            GPU(cudaGetLastError());
            GPU(cudaMemcpyAsync(normal_host,w.jac,bytes,cudaMemcpyDeviceToHost,stream));
            profile.final_bytes=bytes;
            packed=true;
        }
        mark(6);
        wait();
        if(mode==1){
            int val=0;std::memcpy(&val,host+2*d.p+1,sizeof(int));
            if(val!=0)throw std::runtime_error("CUDA Cholesky failed at "+std::to_string(val));
        }
        *objective=host[d.p];
        std::memcpy(gradient,host,d.p*sizeof(double));
        if(mode!=2)std::memcpy(inv_gradient,host+d.p+1,d.p*sizeof(double));
        profile.evaluations++;
        profile.transfer_ms+=interval(0,1)+interval(5,6);
        profile.scatter_ms+=interval(1,2);
        profile.adjoint_ms+=interval(2,3);
        profile.gram_ms+=interval(3,4);
        profile.solve_ms+=interval(4,5);
    }
    void triangular(double *rhs){
        const int p=w.d.p;
        BLAS(cublasDtrsv(blas,CUBLAS_FILL_MODE_LOWER,CUBLAS_OP_N,CUBLAS_DIAG_NON_UNIT,p,h,p,rhs,1));
        BLAS(cublasDtrsv(blas,CUBLAS_FILL_MODE_LOWER,CUBLAS_OP_T,CUBLAS_DIAG_NON_UNIT,p,h,p,rhs,1));
        ++profile.solves;
    }
    void solve(double *rhs){
        const int p=w.d.p;
        const size_t bytes=p*sizeof(double);
        std::memcpy(host,rhs,bytes);
        mark(0);
        GPU(cudaMemcpyAsync(input,host,bytes,cudaMemcpyHostToDevice,stream));
        mark(1);
        triangular(input);
        mark(2);
        GPU(cudaMemcpyAsync(host,input,bytes,cudaMemcpyDeviceToHost,stream));
        mark(3);
        wait();
        std::memcpy(rhs,host,bytes);

        profile.upload_bytes+=bytes;profile.download_bytes+=bytes;
        profile.transfer_ms+=interval(0,1)+interval(2,3);
        profile.solve_ms+=interval(1,2);
    }
    void finish(double *dst){
        if(!packed)throw std::runtime_error("final normal matrix is unavailable");
        const int p=w.d.p;
        for(int i=0;i<p;++i){
            const auto *row=normal_host+size_t(i)*(i+1)/2;
            std::memcpy(dst+size_t(i)*p,row,sizeof(double)*(i+1));
            for(int j=0;j<i;++j)dst[j*p+i]=row[j];
        }
    }
};
template<class F> int checked(char *message,F f) noexcept{
    try{f();return 0;}
    catch(const std::exception &e){std::snprintf(message,512,"%s",e.what());}
    catch(...){std::snprintf(message,512,"unexpected CUDA error");}
    return -1;
}
extern "C" {
int ad_gpu_warm(char *err){
    // Force primary context initialization without allocating model data.
    return checked(err,[](){GPU(cudaFree(nullptr));});
}
int ad_gpu_create(Context **out,const Layout *layout,int mixed,const Point *points,const double *forms,
    const double2 *fixed,const MaskEntry *mask,const Component *parts,const Group *groups,const Site *sites,char *err){
    return checked(err,[&](){
        std::unique_ptr<Context> ctx(new Context());
        ctx->init(*layout,mixed!=0,points,forms,fixed,mask,parts,groups,sites);*out=ctx.release();
    });
}
void ad_gpu_destroy(Context *c){delete c;}
int ad_gpu_reset(Context *c,int mixed,const Group *groups,const Site *sites,const double2 *fixed,char *err){
    return checked(err,[&](){c->reset(mixed!=0,groups,sites,fixed);});
}
void ad_gpu_freeze(Context *c,double a,double b){
    c->w.weight_a=a;c->w.weight_b=b;c->w.freeze=true;
}
int ad_gpu_eval(Context *c,const Site *sites,double scale,const double *alpha,const Aux *extra,int mode,double damping,double *g,double *f,double *z,char *err){
    return checked(err,[&](){c->evaluate(sites,scale,alpha,*extra,mode,damping,g,f,z);});
}
int ad_gpu_solve(Context *c,double *rhs,char *err){return checked(err,[&](){c->solve(rhs);});}
int ad_gpu_final(Context *c,double *h,char *err){return checked(err,[&](){c->finish(h);});}
void ad_gpu_stats(const Context *c,Profile *out){*out=c->profile;}
}
