// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for a strip Lx x Ly with a structured quadrilateral mesh
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

Lx = 0.100;
Ly = 0.020;

nx = 41;   // nodes along x
ny = 9;    // nodes along y

Point(1) = {0,  0,  0, 1.0};
Point(2) = {Lx, 0,  0, 1.0};
Point(3) = {Lx, Ly, 0, 1.0};
Point(4) = {0,  Ly, 0, 1.0};

Line(1) = {1, 2}; // ymin
Line(2) = {2, 3}; // xmax
Line(3) = {3, 4}; // ymax
Line(4) = {4, 1}; // xmin

Line Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Transfinite Curve {1, 3} = nx Using Progression 1;
Transfinite Curve {2, 4} = ny Using Progression 1;
Transfinite Surface {1};
Recombine Surface {1};

// The names are the keys of geometry.yaml::labels, the numbers its values.
Physical Curve("ymin", 1) = {1};
Physical Curve("xmax", 2) = {2};
Physical Curve("ymax", 3) = {3};
Physical Curve("xmin", 4) = {4};
Physical Surface("slab", 5) = {1};
