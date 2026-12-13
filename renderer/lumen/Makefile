API=../../director/include
NV=nvcc -std=c++17 -O3 -I$(API) -arch=sm_120 --use_fast_math -Wno-deprecated-gpu-targets -Xcompiler=-Wno-narrowing -diag-suppress=2361 -diag-suppress=68 -diag-suppress=20044
all: render ray.ptx renderer.so
render: host.cu *.h *.cuh
	$(NV) $< -o $@ -lcufft -ldl
river=../../modules/river_sim/river.cuh
atmo=../../modules/atmosphere_sim/atmosphere.cuh
surf=$(wildcard ../../modules/photoreal_lighting/*.inl ../../modules/water_micro/*.cuh ../../modules/water_micro/*.inl ../../modules/micro_displacement/*.cuh ../../modules/micro_displacement/*.inl) $(wildcard ../../director/materials/*.cuh) ../../modules/uncanny_life/life.cuh
ray.ptx: ray.cu ../../modules/living_city/finish08.cuh common.h *.inl buildstamp.py Makefile ../../modules/uncanny_life/*.inl $(river) $(atmo) $(surf) ../../modules/optics_renderer/optics.cuh
	python buildstamp.py before $@
	$(subst sm_120,compute_86,$(NV)) --ptx $< -o $@.partial
	mv $@.partial $@
	python buildstamp.py after $@
renderer.so: host.cu *.h *.cuh $(atmo) Makefile buildstamp.py
	python buildstamp.py before $@
	$(NV) -Xcompiler=-fPIC -shared $< -o $@.partial -lcufft -ldl
	mv $@.partial $@
	python buildstamp.py after $@
