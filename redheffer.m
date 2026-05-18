function [s11,s12,s21,s22] = redheffer(a11,a12,a21,a22,b11,b12,b21,b22)
I0 = eye(size(a11));
D = a12*inv(I0-b11*a22);
F = b21*inv(I0-a22*b11);

s11 = a11 +D*b11*a21;

s12 = D*b12;
s21 = F*a21;
s22 =  b22 +F*a22*b12;