// Quarter of a two-layer hollow sphere (IPyC, SiC) in the r-z plane (axisymmetric).
// Radii must match geometry.yaml::radii.
SetFactory("OpenCASCADE");
lc = 1.25e-6;
r[] = {350e-6, 390e-6, 425e-6};
Point(100) = {0, 0, 0, lc};
For i In {0:2}
  Point(1 + 2 * i) = {r[i], 0, 0, lc};
  Point(2 + 2 * i) = {0, r[i], 0, lc};
  Circle(10 + i) = {1 + 2 * i, 100, 2 + 2 * i};
EndFor
For i In {0:1}
  Line(20 + i) = {1 + 2 * i, 3 + 2 * i};   // mid-plane z = 0
  Line(30 + i) = {2 + 2 * i, 4 + 2 * i};   // axis r = 0
  Curve Loop(40 + i) = {20 + i, 11 + i, -(30 + i), -(10 + i)};
  Plane Surface(50 + i) = {40 + i};
EndFor
Physical Surface("ipyc", 1) = {50};
Physical Surface("sic", 2) = {51};
Physical Curve("inner", 4) = {10};
Physical Curve("outer", 5) = {12};
Physical Curve("midplane", 6) = {20, 21};
Physical Curve("axis", 7) = {30, 31};
Mesh.ElementOrder = 1;
