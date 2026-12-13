#pragma once
// Coarse visibility index. All bounds are conservative and immutable until
// the scene is destroyed. No occupancy or density threshold enters the index.
#include <array>
namespace atm1848 {
struct RegionIndex {
    static constexpr int n=regionBinCount;
    static constexpr int rows=n+6;
    std::vector<unsigned> table;
    RegionIndex():table(n*rows,0){}
    int bin(float x) const {return int(std::floor((x*.0001220703125f+.5f)*n));}
    bool insert(const Scene& s,int i){
        const Region& r=s.r[i];
        const unsigned bit=1u<<i;
        int lo[5]={n,n,n,n,n},hi[5]={-1,-1,-1,-1,-1};
        for(int k=0;k<8;++k){
            float a=(k&1)?r.nx*r.h:0.f;
            float b=(k&2)?r.ny*r.h:0.f;
            float c=(k&4)?r.nz*r.h:0.f;
            float x=r.origin.x+s.windX*a-s.windZ*c;
            float y=r.origin.y+b;
            float z=r.origin.z+s.windZ*a+s.windX*c;
            // The sun direction is constant across the entire scene.
            float p[5]={x,y,z,x+.51177605f*y/.66366514f,z-.54555830f*y/.66366514f};
            for(int axis=0;axis<5;++axis){
                int j=bin(p[axis]);
                if(j<1||j>=n-1)return false;
                lo[axis]=std::min(lo[axis],j-1);
                hi[axis]=std::max(hi[axis],j+1);
            }
        }
        for(int z=lo[4];z<=hi[4];++z)
            for(int x=lo[3];x<=hi[3];++x)table[x+n*z]|=bit;
        for(int axis=0;axis<3;++axis){
            int low=n*(n+2*axis),high=low+n;
            for(int j=lo[axis];j<n;++j)table[low+j]|=bit;
            for(int j=0;j<=hi[axis];++j)table[high+j]|=bit;
        }
        return true;
    }
    void fill(Scene& s,Texture& index){
        if(s.count<=0||s.count>=maxRegions)return;
        for(int i=0;i<s.count;++i)if(!insert(s,i))return;
        index.allocate<unsigned>(n,rows,0,false,false);
        check(cudaMemcpy2DToArray(index.array,0,0,table.data(),n*sizeof(unsigned),
                                  n*sizeof(unsigned),rows,cudaMemcpyHostToDevice));
        s.motion[maxRegions-1][1]=index.obj;
        s.flags=float(int(s.flags)|8);
    }
};
}
