SetFactory("Built-in");
R = 3.49e-3; h_out = 1.5e-5; h_in = 4.0e-5;
Point(1)={0,0,0,h_in}; Point(2)={R,0,0,h_out}; Point(3)={0,R,0,h_out};
Line(1)={1,2}; Circle(2)={2,1,3}; Line(3)={3,1};
Curve Loop(1)={1,2,3}; Plane Surface(1)={1};
Physical Surface("mox",10)={1};
Physical Curve("surface",20)={2};
Physical Curve("sym_x",40)={1};   // y = 0  -> Clamp_y
Physical Curve("sym_y",41)={3};   // x = 0  -> Clamp_x
Field[1]=Distance; Field[1].CurvesList={2};
Field[2]=Threshold; Field[2].InField=1; Field[2].SizeMin=h_out; Field[2].SizeMax=h_in;
Field[2].DistMin=0; Field[2].DistMax=1.5e-3;
Background Field=2;
Mesh.MeshSizeExtendFromBoundary=0; Mesh.MeshSizeFromPoints=0; Mesh.MeshSizeFromCurvature=0;
Mesh.Algorithm=6;
