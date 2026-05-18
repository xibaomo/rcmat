close all
clear
% maxNumCompThreads(1);
max_order=25;
orderN = (2*max_order+1)^2;
alpha = 0.78; beta = 0;
lambda = 193;
L = 400;
n_inc = 1.563;

k0=2*pi/lambda;
orders = [-max_order:max_order];
[m,n] = meshgrid(orders,orders);
sin_theta = 1.35/4*sqrt(alpha^2+beta^2);
% sin_theta = 0;
phi = 1*pi/3;
cos_theta = sqrt(1-sin_theta^2);
kx_inc = -n_inc*sin_theta*cos(phi);
ky_inc = n_inc*sin_theta*sin(phi);
kz_inc = n_inc*sqrt(1-sin_theta^2);
Gx = lambda/L;
Gy = lambda/L;

I0 = eye(orderN);
Z0 = zeros(orderN);
Kx = zeros(orderN,orderN);
Ky = Kx;
for i = 1:orderN
    Kx(i,i) = kx_inc - m(i)*Gx;
    Ky(i,i) = ky_inc - n(i)*Gy;
end

%vacuum eigen vector
W0 = eye(orderN*2,orderN*2);
Kz_ref = -conj(sqrt(n_inc^2*I0 - Kx*Kx - Ky*Ky));
Kz_trn = conj(sqrt(I0 - Kx*Kx - Ky*Ky));
Kz0 = Kz_trn;
Q0 = [Kx*Ky, I0-Kx*Kx;Ky*Ky-I0,-Kx*Ky];
lam0 = [1i*Kz0,Z0;Z0,1i*Kz0];
V0 = Q0/lam0;

%global s matrix
S11=zeros(orderN*2);S12 = eye(orderN*2);S21=S12;S22=S11;

%homogeneous glass layer
eps1=n_inc^2;t=200;
W1=eye(orderN*2,orderN*2);
Q1=[Kx*Ky,eps1*I0-Kx*Kx;Ky*Ky-eps1*I0,-Ky*Kx];
Kz1 = conj(sqrt(eps1*I0-Kx*Kx-Ky*Ky));
lam1 = [1i*Kz1,Z0;Z0,1i*Kz1];
V1=Q1/lam1;
A1 = W1\W0 + V1\V0;
B1 = W1\W0 - V1\V0;
X1 = expm(-lam1*k0*t);

D = A1 - X1*B1*inv(A1)*X1*B1;
s1_11 = inv(D)*(X1*B1*inv(A1)*X1*A1-B1);
s1_12 = inv(D)*X1*(A1-B1*inv(A1)*B1);

[S11,S12,S21,S22] = redheffer(S11,S12,S21,S22,s1_11,s1_12,s1_12,s1_11);

% add patterned layer. square side length: a
a=20*4; eps=(2.612-1i*0.356)^2; t = 56;
s = L/2 - a/2;
% eps = n_inc^2;
eps_img = ones(L,L);
eps_img(s:s+a-1,s:s+a-1) = eps;
[eps_conv,inv_eps_conv] = img2conv_mat(eps_img,max_order);
[nx,ny] = generate_normal_field(eps_img);
nxx_conv = img2conv_mat(nx.*nx,max_order);
nxy_conv = img2conv_mat(nx.*ny,max_order);
nyy_conv = img2conv_mat(ny.*ny,max_order);
% N_conv = [nxx_conv,nxy_conv;nxy_conv,nyy_conv];
d_eps_conv= inv_eps_conv - eps_conv;
eps_xx_conv = eps_conv + d_eps_conv*nxx_conv;
eps_xy_conv = d_eps_conv*nxy_conv;
eps_yx_conv = d_eps_conv*nxy_conv;
eps_yy_conv = eps_conv + d_eps_conv*nyy_conv;


P11 = Kx*inv_eps_conv*Ky;
P12 = I0 - Kx*inv_eps_conv*Kx;
P21 = Ky*inv_eps_conv*Ky - I0;
P22 = -Ky*inv_eps_conv*Kx;
P = [P11,P12;P21,P22];
Q11 = Kx*Ky + eps_yx_conv;
Q12 = eps_yy_conv - Kx*Kx;
Q21 = Ky*Ky - eps_xx_conv;
Q22 = -Ky*Kx - eps_xy_conv;
Q = [Q11,Q12;Q21,Q22];
OMEGA2 = P*Q;
[W,LAM] = eig(OMEGA2);
LAM = sqrt(LAM);
V=Q*W*inv(LAM);

A = W\W0 + V\V0;
B = W\W0 - V\V0;
X = expm(-LAM*k0*t);
D = A - X*B*inv(A)*X*B;
S2_11 = inv(D)*(X*B*inv(A)*X*A - B);
S2_12 = inv(D)*X*(A-B*inv(A)*B);
[S11,S12,S21,S22] = redheffer(S11,S12,S21,S22,S2_11,S2_12,S2_12,S2_11);

%reflection region
eps_ref=n_inc^2;
Qref=[Kx*Ky,eps_ref*I0-Kx*Kx;Ky*Ky-eps_ref*I0,-Ky*Kx];
Wref=eye(2*orderN,2*orderN);
Lam_ref = [-1i*Kz_ref,Z0;Z0, -1i*Kz_ref];
Vref = Qref/(Lam_ref);
A = W0\Wref + V0\Vref;
B = W0\Wref - V0\Vref;
Sr_11 = -A\B;
Sr_12 = 2*inv(A);
Sr_21 = 0.5*(A-B/A*B);
Sr_22 = B/A;
[S11,S12,S21,S22]=redheffer(Sr_11,Sr_12,Sr_21,Sr_22,S11,S12,S21,S22);

%source
dt=zeros(orderN,1);dt(floor(orderN/2)+1)=1;
% TE
px = -sin(phi);
py = -cos(phi);
% TM
% px = -cos_theta*cos(phi);
% py = cos_theta*sin(phi);
e_src = [px*dt;py*dt];
c_src = e_src;
c_ref = S11*c_src;
c_trn = S21*c_src;
e_ref = c_ref;
e_trn=c_trn;
rx = e_ref(1:orderN);
ry = e_ref(orderN+1:end);
tx=e_trn(1:orderN);
ty = e_trn(orderN+1:end);
rz=-inv(Kz_ref)*(Kx*rx+Ky*ry);
tz=-inv(Kz_trn)*(Kx*tx+Ky*ty);
R2 = abs(rx).^2+abs(ry).^2+abs(rz).^2;
R = real(-Kz_ref)/real(kz_inc)*R2;

T2 = abs(tx).^2 + abs(ty).^2 + abs(tz).^2;
T = real(Kz_trn)/real(kz_inc)*T2;

% disp(T)
% sum(R(:)+T(:))
mid = floor(length(T)/2)+1;
disp(T(mid))
sum(T(:))