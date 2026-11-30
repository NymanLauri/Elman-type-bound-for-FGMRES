function [A,M,b,factor,gamma,rho_B] = convection_diffusion_problem(s)
% Periodic convection-diffusion problem on the unit square.
n = 32;
h = 1/n;
N = n^2;
nu = 0.01;
velocity = [0.15,0.10];

% Second-order centred differences with periodic boundary conditions.
e = ones(n,1);
T = spdiags([-e,2*e,-e],-1:1,n,n);
T(1,n) = -1;
T(n,1) = -1;
K = spdiags([-e,e],[-1,1],n,n);
K(1,n) = -1;
K(n,1) = 1;
I = speye(n);
L = -(kron(I,T)+kron(T,I))/h^2;
M = speye(N)-nu*L;
C = s*(velocity(1)*kron(I,K)+velocity(2)*kron(K,I))/(2*h);
A = M+C;
[x,y] = ndgrid((0:n-1)/n);
b = exp(12*cos(2*pi*x)+6*cos(2*pi*y));
b = b(:)/norm(b(:));
factor = decomposition(M,'chol');
 
B = full(A/M);
% The paper establishes that delta_B = 1.
gamma = 1/norm(B,2);
rho_B = sqrt(max(0,1-gamma^2));

end
