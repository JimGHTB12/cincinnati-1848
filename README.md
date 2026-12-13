# Cincinnati 1848

CUDA/OptiX path tracer, procedural 1848 material shaders, C++ physical motion solvers, and 48 kHz 3D binaural acoustic synthesizer that render a 60-second 4K reconstruction of the Cincinnati riverfront and Newport shoreline on Sunday, September 24, 1848 at 1:55 PM.

The reconstruction is registered against Charles Fontayne and William Southgate Porter's eight-plate *Daguerreotype View of Cincinnati* (Public Library of Cincinnati and Hamilton County).

![1848 Plate 2 daguerreotype (top) vs. pure-code CUDA/OptiX reconstruction (bottom)](registration/plate-2-observation.png)

## Output specifications

- **Resolution and cadence:** `3840x2160`, `24 fps`, `1,440` frames (`60.000 s`), `160` uniform samples per pixel, no neural denoiser.
- **Scene scale:** `4,786,340,372` logical instanced triangles (`136.8M` stored) and `105,000` OptiX hair and fiber curves.
- **Lighting and color:** Physical solar vector for `1:55 PM` local mean time on September 24, 1848 (`41.58 deg` elevation, `223.17 deg` azimuth) with CIECAM16 observer tone mapping and sRGB transfer (`iec61966-2-1`).
- **Audio:** `48 kHz`, 24-bit stereo binaural mix synthesized from physical contact timelines, steamboat acoustics, river water, and valley reflections.
- **External assets:** Human and equine base anatomy geometry used CC0 meshes. The path tracer, procedural materials, weathering, water, smoke, cloth, riverfront architecture, steamboat fleet, and 3D audio engine are pure code with no runtime texture bitmaps, no Blender, no game engines, and no generative video models.

## Repository layout

- `renderer/lumen/` — OptiX/CUDA spectral path tracer (`host.cu`, `*.cuh`, `*.inl`), camera/shutter driver (`film.py`), lossless RGB48 capture (`capture.py`), and 10-bit HEVC conform (`conform.py`).
- `renderer/materials/` — Procedural 1848 brick, limestone, river mud, weathered paint, aged brass, mahogany, glass, wool, hemp, and water BSDF shaders (`*.cuh`).
- `physics/` — Dynamic C++/CUDA/Python simulation code for river hydrodynamics, coal smoke and steam plumes, cloth draping, rope entry, splashing water, pedestrians, carriages, and equine biomechanics.
- `audio/` — Physical 3D binaural acoustic engine (`score.py`, `sources.py`, `space.py`, `ears.py`, `wave.cpp`, `probes.cpp`, `mixdown.py`) and synchronized contact/motion timelines (`inputs/*.csv`).
- `timeline/` — Camera track (`cabinet.csv`) and source-to-edit frame map (`sourceC.csv`).
- `registration/` — Side-by-side angular-scale registration comparison (`plate-2-observation.png`) against Plate 2 of the 1848 daguerreotype.

## Notes on reproducibility

This repository publishes the complete source code and synchronization tables (`367` files, `13.6 MB`). Pre-generated scene geometry caches (`~5.5 GB` across 570 `.npz` files, up to `434 MB` each) are omitted because they exceed standard Git file size limits.

Reference build environment: Linux x86_64, CUDA 13 + OptiX, NVIDIA RTX PRO 6000 Blackwell (`96 GB` VRAM, driver `580.82.07`), Python 3.13, NumPy, SciPy, OpenCV, CuPy, and FFmpeg (`libx265` / `ffv1`).

## Historical interpretation

The 1848 plates anchor camera sightlines, riverfront geometry, steamboat positions, and architectural massing. Surface colors, wind, clouds, water state, individual gestures, and sounds are physical interpretations rather than historical records.
