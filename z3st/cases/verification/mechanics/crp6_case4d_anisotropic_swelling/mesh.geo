// Quarter of a hollow sphere in 2 layers (ipyc, sic) in the r-z plane (axisymmetric).
// Structured mesh: the solution depends on the distance from the centre only, so the
// elements are fine across the layers and coarse along them.
// Radii must match geometry.yaml::radii.
SetFactory("OpenCASCADE");
r[] = {350e-6, 390e-6, 425e-6};
nr[] = {8, 7};   // elements across each layer
nth = 24;                // elements along a quarter circle
Point(100) = {0, 0, 0};
For i In {0:2}
  Point(1 + 2 * i) = {r[i], 0, 0};
  Point(2 + 2 * i) = {0, r[i], 0};
  Circle(10 + i) = {1 + 2 * i, 100, 2 + 2 * i};
  Transfinite Curve {10 + i} = nth + 1;
EndFor
For i In {0:1}
  Line(20 + i) = {1 + 2 * i, 3 + 2 * i};   // mid-plane z = 0
  Line(30 + i) = {2 + 2 * i, 4 + 2 * i};   // axis r = 0
  Transfinite Curve {20 + i, 30 + i} = nr[i] + 1;
  Curve Loop(40 + i) = {20 + i, 11 + i, -(30 + i), -(10 + i)};
  Plane Surface(50 + i) = {40 + i};
  Transfinite Surface {50 + i};
EndFor
Physical Surface("ipyc", 1) = {50};
Physical Surface("sic", 2) = {51};
Physical Curve("inner", 3) = {10};
Physical Curve("outer", 4) = {12};
Physical Curve("midplane", 5) = {20, 21};
Physical Curve("axis", 6) = {30, 31};
Mesh.ElementOrder = 1;
