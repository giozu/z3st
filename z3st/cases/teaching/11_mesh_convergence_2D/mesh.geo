// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for the r-z section of a thick cylinder, structured quadrilaterals.
//  x is the radius, y the axis.
//
//  The number of nodes across the wall can be set from the command line:
//      gmsh mesh.geo -2 -setnumber nr 17
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

Ri = 0.010;
Ro = 0.050;
Lz = 0.010;

DefineConstant[ nr = {9, Name "nr"} ];   // nodes across the wall
nz = 3;                                  // nodes along the axis

Point(1) = {Ri, 0,  0};
Point(2) = {Ro, 0,  0};
Point(3) = {Ro, Lz, 0};
Point(4) = {Ri, Lz, 0};

Line(1) = {1, 2}; // bottom
Line(2) = {2, 3}; // outer radius
Line(3) = {3, 4}; // top
Line(4) = {4, 1}; // inner radius

Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Transfinite Curve {1, 3} = nr;
Transfinite Curve {2, 4} = nz;
Transfinite Surface {1};
Recombine Surface {1};

Physical Curve("inner_radius", 1) = {4};
Physical Curve("outer_radius", 2) = {2};
Physical Curve("bottom", 3) = {1};
Physical Curve("top", 4) = {3};
Physical Surface("wall", 10) = {1};
