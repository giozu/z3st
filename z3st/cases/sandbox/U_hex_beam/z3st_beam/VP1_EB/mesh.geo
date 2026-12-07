// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for the IAEA VP1 duct as a 1D beam along x, the nodes of
//  ../../VP1/mesh.geo (nz = 80, stations as nodes), so that beam_EB and
//  regime beam share the mesh
//
//  Author: Bianca Funaro
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

H = 4.0;     // height (m)
nz = 80;     // elements, h = H / nz = 0.05 m

z_cb  = 1.5;   // core_bottom (m)
z_ct  = 2.5;   // core_top (m)
z_lrp = 3.0;   // LRP (m)

Point(1) = {0.0,   0, 0, 1.0};
Point(2) = {z_cb,  0, 0, 1.0};
Point(3) = {z_ct,  0, 0, 1.0};
Point(4) = {z_lrp, 0, 0, 1.0};
Point(5) = {H,     0, 0, 1.0};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 5};

Transfinite Curve {1} = Round(z_cb / H * nz) + 1;
Transfinite Curve {2} = Round((z_ct - z_cb) / H * nz) + 1;
Transfinite Curve {3} = Round((z_lrp - z_ct) / H * nz) + 1;
Transfinite Curve {4} = Round((H - z_lrp) / H * nz) + 1;

Physical Point("bottom")      = {1};
Physical Point("core_bottom") = {2};
Physical Point("core_top")    = {3};
Physical Point("LRP")         = {4};
Physical Point("top")         = {5};
Physical Curve("steel")       = {1, 2, 3, 4};
