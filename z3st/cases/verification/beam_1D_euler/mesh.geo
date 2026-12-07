// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for a 1D beam along x, with a node at mid-length (point load)
//
//  Author: Bianca Funaro
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

L = 4.0;       // length (m)
n_half = 20;   // elements per half

Point(1) = {0,     0, 0, 1.0};
Point(2) = {L / 2, 0, 0, 1.0};
Point(3) = {L,     0, 0, 1.0};

Line(1) = {1, 2};
Line(2) = {2, 3};

Transfinite Curve {1, 2} = n_half + 1;

Physical Point("bottom") = {1};
Physical Point("mid")    = {2};
Physical Point("top")    = {3};
Physical Curve("steel")     = {1};
Physical Curve("steel_top") = {2};
