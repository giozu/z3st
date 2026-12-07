// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for a 1D bar along x (regime beam with the heat solve)
//
//  Author: Bianca Funaro
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

L = 2.0;    // length (m)
nz = 40;    // elements

Point(1) = {0, 0, 0, 1.0};
Point(2) = {L, 0, 0, 1.0};
Line(1) = {1, 2};
Transfinite Curve {1} = nz + 1;

Physical Point("bottom") = {1};
Physical Point("top")    = {2};
Physical Curve("steel")  = {1};
