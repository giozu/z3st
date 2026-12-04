// Quarter of a coated particle in the r-z plane (axisymmetric): kernel and four layers.
// Radii must match geometry.yaml::radii.
SetFactory("OpenCASCADE");
lc = 2.5e-6;
r[] = {250e-6, 350e-6, 390e-6, 425e-6, 465e-6};
Point(100) = {0, 0, 0, lc};
For i In {0:4}
  Point(1 + 2 * i) = {r[i], 0, 0, lc};
  Point(2 + 2 * i) = {0, r[i], 0, lc};
  Circle(10 + i) = {1 + 2 * i, 100, 2 + 2 * i};
EndFor
Line(19) = {100, 1};   // mid-plane z = 0, kernel
Line(29) = {100, 2};   // axis r = 0, kernel
Curve Loop(39) = {19, 10, -29};
Plane Surface(49) = {39};
For i In {0:3}
  Line(20 + i) = {1 + 2 * i, 3 + 2 * i};   // mid-plane z = 0
  Line(30 + i) = {2 + 2 * i, 4 + 2 * i};   // axis r = 0
  Curve Loop(40 + i) = {20 + i, 11 + i, -(30 + i), -(10 + i)};
  Plane Surface(50 + i) = {40 + i};
EndFor
Physical Surface("kernel", 1) = {49};
Physical Surface("buffer", 2) = {50};
Physical Surface("ipyc", 3) = {51};
Physical Surface("sic", 4) = {52};
Physical Surface("opyc", 5) = {53};
Physical Curve("outer", 6) = {14};
Physical Curve("midplane", 7) = {19, 20, 21, 22, 23};
Physical Curve("axis", 8) = {29, 30, 31, 32, 33};
Mesh.ElementOrder = 1;
