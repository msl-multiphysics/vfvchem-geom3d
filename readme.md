![VFVChem](vfvchem.png)
# **Vertex-Centered Finite Volume Method Solver for Chemical Engineering Applications (VFVChem)**
3D Geometry Creation Utility
Copyright (c) 2026 VFVChem Development Team

## Overview
VFVChem is a vertex-centered finite volume method (FVM) solver for chemical engineering systems.
This is the 3D geometry creation utility. The solver itself may be found [here](https://github.com/msl-multiphysics/vfvchem-vfvm3d).

**Note:** The project is under active development. The API and numerical models may change between releases.

## Related Codebases
- [3D solver](https://github.com/msl-multiphysics/vfvchem-vfvm3d)
- [2D solver](https://github.com/msl-multiphysics/vfvchem-vfvm2d) and [2D geometry utility](https://github.com/msl-multiphysics/vfvchem-geom2d)

## Features
- Creates `.obj` files representing 3D geometries for use in VFVChem.
- Geometries may have multiple domains, boundaries, and interfaces.
- Primitives: box, extruded polyline, and cylinder (extruded n-gon).
- Boolean operators: union, intersection, and difference.

## Examples
Download the project, change to the `vfvchem_geom3d` directory, and run the `quickstart.rs` example:
```sh
cargo run --release --example quickstart
```

Other examples may be found in the `examples` folder.

## AI Usage
The author independently developed the API design and software architecture.
AI assistance with manual intervention was used to write most of the internal code.

## Contributing
Due to limited maintenance capacity, we are not currently accepting external contributions. However, users are welcome to fork and modify the repository in accordance with the MIT License.

## License
This software is available under the MIT License. See [`license.txt`](license.txt) for details.
