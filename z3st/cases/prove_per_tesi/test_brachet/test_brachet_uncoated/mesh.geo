SetFactory("OpenCASCADE");

Ri    = 4.18e-3;     // Raggio interno Zircaloy (m)
Ro    = 4.75e-3;     // Raggio esterno Zircaloy / interfaccia Cr (m)
Lz    = 490.0e-3;    // Altezza totale provino (m)

n_C = 11;     // nodes across the cladding
n_z = 40;     // nodes along z

// Points of the rectangle
Point(1) = {Ri, 0, 0};
Point(2) = {Ro, 0, 0};
Point(3) = {Ro, Lz, 0};
Point(4) = {Ri, Lz, 0};

// Perimeter lines
Line(1) = {1, 2};  // bottom, cladding
Line(2) = {2, 3};  // outer radius of cladding
Line(3) = {3, 4};  // top, cladding
Line(4) = {4, 1};  // inner radius of cladding

// Surface generation
Curve Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

// Mesh settings
Transfinite Line {1, 3} = n_C;
Transfinite Line {2, 4} = n_z Using Bump 0.2; // infittimento alle estremità
Transfinite Surface {1};
Recombine Surface {1};

// Physical groups
Physical Surface("zircaloy", 10) = {1};
Physical Curve("inner", 1) = {4};
Physical Curve("outer", 2) = {2};
Physical Curve("bottom", 3) = {1};
Physical Curve("top", 4) = {3};
