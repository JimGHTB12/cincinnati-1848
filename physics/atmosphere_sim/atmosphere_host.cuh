#pragma once
// Only include in host code. Link -latmosphere. One Engine per current CUDA device.
namespace atm1848 {
class Engine {
    void* impl;
public:
    explicit Engine(const char* directory, int quality=1);
    ~Engine();
    Engine(const Engine&)=delete;
    Engine& operator=(const Engine&)=delete;
    // Uses the default stream. Consume before calling sample again. Time in seconds.
    const void* sample(double t);
    void reset();
    int count() const;
    // Optional diagnostics. Each row-major float4 voxel is (coal, steam, T_sun, T_sky).
    const void* volume(int index) const;
    const void* descriptor() const;
};
}
