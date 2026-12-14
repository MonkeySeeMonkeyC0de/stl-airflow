# STL Airflow

Explore the airflow around a 3D model moving through still air. Rotate the full STL, peel back color-coded layers, and compare object speeds on a shared scale.

## Quick start

Use MATLAB R2020b or newer with the built-in `stlread`. Put `stlAirflow.m` in your current folder or on your MATLAB path. Try the sphere demo first.

```matlab
stlAirflow('demo', [5 15 30], [1 0 0], 32);
```

Run `stlAirflow` without arguments to choose an STL and enter speeds interactively. You can also supply a file path directly.

```matlab
r = stlAirflow('body.stl', [10 20 30], [1 0 0], 48);
```

- **Speeds** are object speeds in m/s. The camera follows the object, so travel along +X produces incoming air moving along −X.
- **Direction** is a nonzero vector in STL coordinates. Rotating the view changes the camera. To change the direction of travel, rerun the solver with a new vector.
- **Resolution** is the number of cells across the longest dimension, from 12 to 80. Start at 32. Compare 48 and 64 to check how sensitive a feature is to the grid. Higher settings can require substantially more RAM.

## Explore the flow

Drag the 3D view to rotate. Select XY, XZ or YZ and move **Depth** to peel layers. Use **−1** and **+1** for single-cell steps, or peel from the other side. Switch to a single plane or 2D section to inspect a particular depth. Colors give airspeed relative to the object. The arrows in 2D show the in-plane velocity.

**Compare geometry** shows the original STL next to the grid cells used for the calculation. Rendering preserves the imported triangles at every resolution. Small openings and thin parts can disappear on the computational grid. A closed solid works best. For imperfect meshes the importer can estimate the interior using three ray directions. Inspect this estimate before interpreting the flow. The source file stays unchanged.

## Use the results without a window

```matlab
r = stlAirflow('demo', [10 20], [1 0 0], 32, false);
S = 20;
relativeSpeed = S * r.speedRatio;
relativeVelocityX = S * r.u;
stillAirFrameX = S * (r.u + r.direction(1));
```

Arrays are indexed in X, Y, Z order along `r.x`, `r.y`, and `r.z` in STL units. Cells inside the solid contain NaN velocities. Run `testStlAirflow` for a quick numerical check using the built-in sphere.

## Model limits

The solver uses steady incompressible potential flow with slip walls. It solves for a unit speed on a finite-volume grid, then scales the field linearly for each speed. The grid is uniform near the model and stretches toward the outer boundary. The calculation omits boundary layers, viscous drag, separation, turbulence, wakes and compressibility. Use it for qualitative exploration. A small linear solver residual does not establish physical accuracy.
