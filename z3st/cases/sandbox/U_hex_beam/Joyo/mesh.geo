// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
//
//  Gmsh GEO for the 1D beam of the Joyo duct, free bowing S8-S10 (Ohgama et al. 2025)
//
//  gmsh $(python -m z3st.utils.geo_args) mesh.geo -1 -o mesh.msh
//
// --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

SetFactory("Built-in");

// H and nz from geometry.yaml (geo_args); the stations block is nested, so
// its values are repeated here and checked against geometry.yaml by beam_ET.py
If (!Exists(H))  H = 2.970; EndIf    // height (m)
If (!Exists(nz)) nz = 297;  EndIf    // elements along the height, h = H / nz

// Stations (m): bottom of the nozzle, core support plate (pivot), D01..D10 (the measured heights), top
zs[] = {0.0, 0.53, 1.10, 1.30, 1.50, 1.70, 1.90, 2.10, 2.30, 2.50, 2.70, 2.90, H};

// 13 points on the beam axis (x), 12 lines between neighbours, and one Transfinite Curve per line with Round(length / H * nz) + 1 nodes (uniform h = H / nz).

n=#zs[];
For i In {0:n-1}
    Point(i+1)={zs[i],0,0,1.0};
    EndFor

For j In {0:n-2}
    Line(j+1)={j+1,j+2};
    Transfinite Curve{j+1}=Round((zs[j+1]-zs[j])/H*nz)+1;
    EndFor

// the physical groups. Points: bottom, plate, D01 ... D10, top (the names of the stations of
// geometry.yaml; D01 is the point of zs[2]). Curves: steel, all the lines in one group.

Physical Point("bottom") = {1};
Physical Point("plate")  = {2};
For i In {1:n-3}
  Physical Point(Sprintf("D%02g", i)) = {i + 2};
EndFor
Physical Point("top")    = {n};
Physical Curve("steel")  = {1:n-1};      // all the lines in one group: {1:n-1}
