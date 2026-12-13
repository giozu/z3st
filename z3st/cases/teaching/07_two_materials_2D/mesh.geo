// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for a strip of two layers with a structured quadrilateral mesh
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

L1 = 0.060;   // steel layer (m)
Lx = 0.100;   // total thickness (m)
Ly = 0.020;

n1 = 25;   // nodes across the steel layer
n2 = 17;   // nodes across the insulation layer
ny = 9;    // nodes along y

Point(1) = {0,  0,  0};
Point(2) = {L1, 0,  0};
Point(3) = {Lx, 0,  0};
Point(4) = {Lx, Ly, 0};
Point(5) = {L1, Ly, 0};
Point(6) = {0,  Ly, 0};

Line(1) = {1, 2}; // ymin, steel
Line(2) = {2, 3}; // ymin, insulation
Line(3) = {3, 4}; // xmax
Line(4) = {4, 5}; // ymax, insulation
Line(5) = {5, 6}; // ymax, steel
Line(6) = {6, 1}; // xmin
Line(7) = {2, 5}; // interface

Curve Loop(1) = {1, 7, 5, 6};
Plane Surface(1) = {1};
Curve Loop(2) = {2, 3, 4, -7};
Plane Surface(2) = {2};

Transfinite Curve {1, 5} = n1;
Transfinite Curve {2, 4} = n2;
Transfinite Curve {3, 6, 7} = ny;
Transfinite Surface {1, 2};
Recombine Surface {1, 2};

// One Physical Surface per material. The interface is not a physical group.
Physical Curve("ymin", 1) = {1, 2};
Physical Curve("xmax", 2) = {3};
Physical Curve("ymax", 3) = {4, 5};
Physical Curve("xmin", 4) = {6};
Physical Surface("steel", 10) = {1};
Physical Surface("insulation", 11) = {2};
