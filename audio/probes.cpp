// Six-port Cartesian digital waveguide mesh. Uniform characteristic admittance.
// Eliminating directed traveling waves yields p(n+1) = sum_neighbors/3 - p(n-1).
// A closed port holds the local pressure as its ghost neighbor.
#include <algorithm>
#include <vector>
#include <cmath>
extern "C" void scatter3d(int nx,int ny,int nz,int nt,const unsigned char* solid,
                          const float* sponge,const float* excitation,
                          const int* inject,const float* iw,const int* probe,
                          const float* pw,float* output,int receivers){
    const int sy=nx,sz=nx*ny,total=nx*ny*nz;
    std::vector<float> a(total),b(total);
    float* now=a.data();
    float* old=b.data();
    std::vector<int> boundary;
    for(int z=1;z<nz-1;++z) for(int y=1;y<ny-1;++y) for(int x=1;x<nx-1;++x){
        int j=z*sz+y*sy+x;
        if(!solid[j] && (solid[j-1] || solid[j+1] || solid[j-sy] || solid[j+sy]
                          || solid[j-sz] || solid[j+sz])) boundary.push_back(j);
    }
    for(int n=0;n<nt;++n){
        for(int z=1;z<nz-1;++z) for(int y=1;y<ny-1;++y){
            const int row=z*sz+y*sy;
            for(int j=row+1;j<row+nx-1;++j){
                float incoming=now[j+1]+now[j-1]+now[j+sy]+now[j-sy]+now[j+sz]+now[j-sz];
                float r=sponge[j];
                old[j]=r*(incoming/3.f-r*old[j]);
            }
        }
        for(int j:boundary){
            int count=solid[j-1]+solid[j+1]+solid[j-sy]+solid[j+sy]+solid[j-sz]+solid[j+sz];
            old[j]+=sponge[j]*now[j]*(count/3.f);
        }

        for(int k=0;k<8;++k) old[inject[k]]+=excitation[n]*iw[k];
        // One injection, all stereo receiver trajectories. Each probe has
        // fixed coordinates during propagation of this impulse.
        for(int m=0;m<receivers;m++){
            float sample=0;
            for(int k=8*m;k<8*m+8;k++) sample+=old[probe[k]]*pw[k];
            output[n*receivers+m]=sample;
        }
        std::swap(now,old);
    }
}
