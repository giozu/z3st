// Axisymmetric thin tube, r/h = 20, short axial slice
SetFactory("OpenCASCADE");

Ri = 0.00975;
Ro = 0.01025;
Lz = 0.001;

Point(1) = {Ri, 0, 0};
Point(2) = {Ro, 0, 0};
Point(3) = {Ro, Lz, 0};
Point(4) = {Ri, Lz, 0};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};
Transfinite Line {1, 3} = 17;
Transfinite Line {2, 4} = 3;
Transfinite Surface {1};
Recombine Surface {1};

Physical Surface("tube", 10) = {1};
Physical Curve("inner", 1) = {4};
Physical Curve("outer", 2) = {2};
Physical Curve("bottom", 3) = {1};
Physical Curve("top", 4) = {3};
