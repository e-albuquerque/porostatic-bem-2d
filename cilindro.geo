// Cilindro espesso vazado / poco circular (anel a <= r <= b) para Poroelastoestatica 2D
a = 1.0;
b = 2.0;
ref_in  = 0.14;
ref_out = 0.16;

// Centro geometrico
Point(1) = { 0.0,  0.0, 0.0, ref_in};

// Contorno circular externo drenado (r = b)
Point(2) = { b,  0.0, 0.0, ref_out};
Point(3) = { 0.0,  b, 0.0, ref_out};
Point(4) = {-b,  0.0, 0.0, ref_out};
Point(5) = { 0.0, -b, 0.0, ref_out};

Circle(1) = {2, 1, 3};
Circle(2) = {3, 1, 4};
Circle(3) = {4, 1, 5};
Circle(4) = {5, 1, 2};
Line Loop(1) = {1, 2, 3, 4};

// Cavidade circular interna / parede do poco (r = a)
Point(6) = { a,  0.0, 0.0, ref_in};
Point(7) = { 0.0,  a, 0.0, ref_in};
Point(8) = {-a,  0.0, 0.0, ref_in};
Point(9) = { 0.0, -a, 0.0, ref_in};

Circle(5) = {6, 1, 7};
Circle(6) = {7, 1, 8};
Circle(7) = {8, 1, 9};
Circle(8) = {9, 1, 6};
Line Loop(2) = {5, 6, 7, 8};

// Discretizacao angular uniforme (80 elementos externos + 48 internos = 128 elementos)
Transfinite Curve {1, 2, 3, 4} = 21;
Transfinite Curve {5, 6, 7, 8} = 13;

// Dominio poroso anelar 2D com cavidade interna
Plane Surface(1) = {1, 2};

Physical Curve("outer") = {1, 2, 3, 4};
Physical Curve("inner") = {5, 6, 7, 8};
Physical Surface("surf1") = {1};
