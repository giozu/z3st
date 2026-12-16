// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for a 3D hexagonal shell (assembly wrapper), hexahedral mesh,
//  with the VP2 temperature kinks (|y| = Rm/2) on element faces
//
//  Author: Bianca Funaro
//  Version: 0.4.1 (2026)
//
//  Copy of IAEA/VP1/mesh.geo. The 4 side corners are split by a cross line
//  at y = +-yk, which replaces the radial line of that corner; the sides that
//  contain a new point are split into a long and a short piece.
//
//  Parameters can be overridden from the command line, e.g.
//    gmsh -setnumber D 0.25 -setnumber H 1.5 mesh_VP2.geo -3
//  Allrun passes them from 3d/geometry.yaml through z3st.utils.geo_args.
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

If (!Exists(D))  D  = 0.200;  EndIf  // outer circumscribed diameter (m)
If (!Exists(H))  H  = 1.000;  EndIf  // height (m)
If (!Exists(t))  t  = 0.0045; EndIf  // wall thickness (m)
If (!Exists(nf)) nf = 20;     EndIf  // elements along each flat
If (!Exists(nt)) nt = 3;      EndIf  // elements through the thickness
If (!Exists(nz)) nz = 40;     EndIf  // elements along the height
If (!Exists(m))  m  = 1;      EndIf  // elements along each short piece of a split side

Ro = D / 2;                          // outer circumradius
Ri = Ro - 2 * t / Sqrt(3);           // inner circumradius (flats offset by t)
dR = Ro - Ri;                        // 2t / Sqrt(3)
If (!Exists(orientation)) orientation = "vertical"; EndIf // hexagon orientation
// it can be modified with -setstring orientation, but the kink planes y = +-yk
// fall on the side corners only with orientation vertical

// vertical: vertices at 90, 150, ..., 30 deg -> flats parallel to the y-axis
If (StrCmp(orientation, "vertical") == 0)
  a0 = Pi / 2;
Else
  Error("mesh_VP2.geo needs orientation vertical");
  Abort;
EndIf

// Vertices at 90, 150, ..., 30 deg
For i In {0:5}
  a = a0 + i * Pi / 3;
  Point(1 + i) = {Ri * Cos(a), Ri * Sin(a), 0, 1.0};  // inner: 1-6
  Point(7 + i) = {Ro * Cos(a), Ro * Sin(a), 0, 1.0};  // outer: 7-12
EndFor

// side corners: kink planes |y| = yk = Rm/2 on element faces (P_in 13-16, P_out 17-20)
ex = Cos(a0);
ey = Sin(a0);
nx = -Sin(a0);
ny = Cos(a0);
side[] = {1, 2, 4, 5};
For k In {0:3}
  i = side[k];
  a = a0 + i * Pi / 3;
  sign_e = 2 * Cos(i * Pi / 3);          // sign along e +-1
  sign_n = Sin(i * Pi / 3) / Sin(Pi / 3); // sign along n +-1
  // P_in: from the inner corner, (dR/4) along e towards the kink, (dR/2) cos30 along n towards the axis
  Point(13 + k) = {Ri * Cos(a) + sign_e * dR / 4 * ex - sign_n * dR / 2 * Cos(Pi / 6) * nx,
                   Ri * Sin(a) + sign_e * dR / 4 * ey - sign_n * dR / 2 * Cos(Pi / 6) * ny, 0, 1.0};
  // P_out: from the outer corner, (dR/4) along e back to the kink, 0 along n (flat parallel to e)
  Point(17 + k) = {Ro * Cos(a) - sign_e * dR / 4 * ex, Ro * Sin(a) - sign_e * dR / 4 * ey, 0, 1.0};
  // P_out': on the outer vertical flat at the height of the inner corner, so that the inner short
  // piece P_in -> Pi has an outer partner and the corner element stays convex (21-24)
  Point(21 + k) = {Ro * Cos(a), Ri * Sin(a), 0, 1.0};
EndFor

// Sides without a new point (For ... In takes only a range in gmsh, so they are listed)
Line(2)  = {2, 3};    Line(5)  = {5, 6};    // inner vertical
Line(7)  = {7, 8};    Line(9)  = {9, 10};   // outer sloped
Line(10) = {10, 11};  Line(12) = {12, 7};

// Radial lines left at the top and bottom corners (0, 3): 13, 16
Line(13) = {1, 7};    Line(16) = {4, 10};

// Cross lines P_in -> P_out at the side corners 1, 2, 4, 5: 14, 15, 17, 18
For k In {0:3}
  i = side[k];
  Line(13 + i) = {13 + k, 17 + k};
EndFor

// Inner sloped sides 1, 3, 4, 6: long piece keeps the tag, short piece 21-24
// (original direction i -> i + 1 kept)
Line(1)  = {1, 13};   Line(21) = {13, 2};   // Pi0 -> P_in1 -> Pi1
Line(22) = {3, 14};   Line(3)  = {14, 4};   // Pi2 -> P_in2 -> Pi3
Line(4)  = {4, 15};   Line(23) = {15, 5};   // Pi3 -> P_in4 -> Pi4
Line(24) = {6, 16};   Line(6)  = {16, 1};   // Pi5 -> P_in5 -> Pi0

// Outer vertical sides 8, 11: central piece keeps the tag; short pieces 25-28 (Po -> P_out,
// in the sloped sectors) and 29-32 (P_out -> P_out', in the vertical sectors)
Line(25) = {8, 17};   Line(29) = {17, 21};  Line(8)  = {21, 22};  Line(30) = {22, 18};  Line(26) = {18, 9};
Line(27) = {11, 19};  Line(31) = {19, 23};  Line(11) = {23, 24};  Line(32) = {24, 20};  Line(28) = {20, 12};
// Po1 -> P_out1 -> P_out'1 -> P_out'2 -> P_out2 -> Po2;  Po4 -> P_out4 -> P_out'4 -> P_out'5 -> P_out5 -> Po5

// Node counts (nodes = elements + 1): opposite sides of each sector match
//   sloped sector:   inner long nf  = outer short m + outer sloped (nf - m)
//   vertical sector: inner m + nf + m = outer m + nf + m
Transfinite Curve {1, 2, 3, 4, 5, 6} = nf + 1;
Transfinite Curve {7, 9, 10, 12}     = nf - m + 1;
Transfinite Curve {8, 11}            = nf + 1;
Transfinite Curve {21:32}            = m + 1;
Transfinite Curve {13:18}            = nt + 1;

// Six sectors, clockwise from +z: inner side, corner line, outer side reversed, corner line reversed.
// Transfinite corners: inner start, inner end, outer end, outer start.
Curve Loop(1) = {1, 14, -25, -7, -13};         // sloped, corner 1 at the end
Curve Loop(2) = {21, 2, 22, 15, -30, -8, -29, -14};   // vertical, corners 1 and 2
Curve Loop(3) = {3, 16, -9, -26, -15};         // sloped, corner 2 at the start
Curve Loop(4) = {4, 17, -27, -10, -16};        // sloped, corner 4 at the end
Curve Loop(5) = {23, 5, 24, 18, -32, -11, -31, -17};  // vertical, corners 4 and 5
Curve Loop(6) = {6, 13, -12, -28, -18};        // sloped, corner 5 at the start
corner0[] = {1, 13, 17, 7};
corner1[] = {13, 14, 18, 17};
corner2[] = {14, 4, 10, 18};
corner3[] = {4, 15, 19, 10};
corner4[] = {15, 16, 20, 19};
corner5[] = {16, 1, 7, 20};
For s In {1:6}
  Plane Surface(s) = {s};
  Recombine Surface {s};
EndFor
Transfinite Surface {1} = corner0[];
Transfinite Surface {2} = corner1[];
Transfinite Surface {3} = corner2[];
Transfinite Surface {4} = corner3[];
Transfinite Surface {5} = corner4[];
Transfinite Surface {6} = corner5[];

// Extrude each sector into nz hexahedral layers: sK[0] top, sK[1] volume,
// sK[2..] lateral faces in curve-loop order (one face per curve)
s0[] = Extrude {0, 0, H} { Surface{1}; Layers{nz}; Recombine; };
s1[] = Extrude {0, 0, H} { Surface{2}; Layers{nz}; Recombine; };
s2[] = Extrude {0, 0, H} { Surface{3}; Layers{nz}; Recombine; };
s3[] = Extrude {0, 0, H} { Surface{4}; Layers{nz}; Recombine; };
s4[] = Extrude {0, 0, H} { Surface{5}; Layers{nz}; Recombine; };
s5[] = Extrude {0, 0, H} { Surface{6}; Layers{nz}; Recombine; };

// Physical groups: tags match geometry.yaml (volumes 1-9, surfaces 10+)
Physical Surface("bottom", 10) = {1:6};
Physical Surface("top", 11)    = {s0[0], s1[0], s2[0], s3[0], s4[0], s5[0]};
Physical Volume("steel", 1)    = {s0[1], s1[1], s2[1], s3[1], s4[1], s5[1]};

// One group per side of the hexagon (MOOSE VP1 face1..face6): faceN = outer side 6 + N,
// faceN_in = inner side N. A short piece goes to the side it lies on, not to its sector.
Physical Surface("face1", 21) = {s0[5]};                  // 7
Physical Surface("face2", 22) = {s0[4], s1[6], s1[7], s1[8], s2[5]};    // 25, 30, 8, 29, 26
Physical Surface("face3", 23) = {s2[4]};                  // 9
Physical Surface("face4", 24) = {s3[5]};                  // 10
Physical Surface("face5", 25) = {s3[4], s4[6], s4[7], s4[8], s5[5]};    // 27, 32, 11, 31, 28
Physical Surface("face6", 26) = {s5[4]};                  // 12
Physical Surface("face1_in", 31) = {s0[2], s1[2]};        // 1, 21
Physical Surface("face2_in", 32) = {s1[3]};               // 2
Physical Surface("face3_in", 33) = {s1[4], s2[2]};        // 22, 3
Physical Surface("face4_in", 34) = {s3[2], s4[2]};        // 4, 23
Physical Surface("face5_in", 35) = {s4[3]};               // 5
Physical Surface("face6_in", 36) = {s4[4], s5[2]};        // 24, 6
