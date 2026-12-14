// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for the 1D beam of the slenderness sweep: no interior stations
//
//  gmsh -setnumber H <L> -setnumber nz 80 mesh.geo -1 -o mesh.msh   (sweep.py)
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

If (!Exists(H))  H = 4.000; EndIf    // length (m)
If (!Exists(nz)) nz = 80;   EndIf    // elements, h = H / nz

// The beam axis is x
Point(1) = {0.0, 0, 0, 1.0};
Point(2) = {H,   0, 0, 1.0};
Line(1) = {1, 2};
Transfinite Curve {1} = nz + 1;

// Physical groups: the regions of boundary_conditions.yaml
Physical Point("bottom") = {1};
Physical Point("top")    = {2};
Physical Curve("steel")  = {1};
