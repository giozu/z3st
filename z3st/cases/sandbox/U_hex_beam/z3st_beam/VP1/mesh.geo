// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for the IAEA duct as a 1D beam along x (400 elements, as VP1 num_layers)
//
//  Author: Bianca Funaro
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

H = 4.0;    // height (m)
nz = 400;   // elements; nodes at 1.5, 2.5 and 3.0 m

Point(1) = {0, 0, 0, 1.0};
Point(2) = {H, 0, 0, 1.0};
Line(1) = {1, 2};
Transfinite Curve {1} = nz + 1;

Physical Point("bottom") = {1};
Physical Point("top")    = {2};
Physical Curve("steel")  = {1};
