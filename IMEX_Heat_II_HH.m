% Clear workspace
clc; clear; close all;

% Parameters
T = 0.1;
Nx = 8; x = linspace(0,1,Nx+2)';
Ny = 8; y = linspace(0,1,Ny+2)';
dx = x(2) - x(1);
dy = x(2) - x(1);
dt = 0.5*dx^2;
Nt = floor(T/dt);
T_a = Nt; dt_a = 1;
lambda1 = dt/(dx^2);

% Initial data
f0 = ones(Nx*Ny, 1); % Initialize f0

%系数矩阵
t = linspace(0, T, Nt); % 100 个均匀分布的点
a = 100./(t+1);
a = flip(a);
A1 = diag(a);
A2 = diag(a);

%matrix
LL = diag(-2*ones(Nx, 1)) + diag(ones(Nx-1, 1), 1) + diag(ones(Nx-1, 1), -1);
P = diag(ones(Nt*Nx*Ny,1))-lambda1*kron(A1,kron(eye(Nx),LL))-lambda1*kron(A2,kron(LL,eye(Ny)));
Q = kron(diag(ones(Nt-1,1),1),eye(Nx*Ny));
H = P-Q;
F = ones(Nx*Nt*Ny,1);
F((Nt-1)*Nx*Ny+1:end) = f0;

% Evolution loop
u0 = ones(Nx*Nt*Ny,1);
u = u0;
u_original=H\F;
for k = 1:floor(T_a/dt_a)
    k
    u = (eye(size(u,1))+dt_a*H)\(u + dt_a*F);
end

uu = u_original(1:Nx*Ny);
%plot(uu)

%% D-Sch
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameters
Np = 2^8; L = -Nx*Ny; R = Nx*Ny;
p = linspace(L,R,Np+1)';  dp = p(2)-p(1);

%%QFT matrix
nqp = log2(Np);
mup = 2*pi*(-Np/2:Np/2-1)/(R-L); mup=mup';
Sp = ones(1,Np);  Sp(2:2:end) = -1;   Sp = diag(Sp);
Fp = Sp*QFTmtx(nqp);    iFp = iQFTmtx(nqp)*Sp;

alpha = 1;
ep = p;  ep(ep<0) = alpha*ep(ep<0);
UY = [u0;1];
C = zeros(Np,1);
for j = 1:Np
    C(j,1) = exp(-abs(ep(j)));
end
c0 = kron(C,UY);
C0 = reshape(c0,length(u0)+1,Np)';
Ix = speye(length(u0)+1,length(u0)+1);
C0 = iFp*C0*(Ix');C0=C0';
c0 = C0(:);

% Construct sparse matrix H
H = sparse([-H,F;zeros(1,length(u0)),0]);

% Compute Hermitian and anti-Hermitian parts
H1 = (H+H')/2;  % Hermitian part
H2 = (H-H')/(2*1i);  % Anti-Hermitian part

% Compute eigenvalues (largest and smallest real parts)
e_largest = eigs(H1, 6, 'largestreal');
e_smallest = eigs(H1, 6, 'smallestreal');

% Construct HD using sparse matrices
Dmup = spdiags(mup, 0, Np, Np);  % Diagonal matrix of eta
HD = kron(Dmup, H1) - kron(speye(Np), H2);  % Sparse Kronecker product

% Time evolution loop
c = c0;  % Initialize c
for kk = 1:floor(T_a/dt_a)
    kk
    % Update c using implicit Euler method
    c = (speye(size(HD))+1i*dt_a*HD)\c; 
end

%%Grid values
C = reshape(c,length(u0)+1,Np)';
W = real(Fp*C*(Ix'));
W = W';

%% Numerical solutions recovered by two formulas 
dp1 = 0.01;
ppp=0:dp1:R-2;

% Preallocate error arrays
Rhoerr1 = zeros(size(ppp));
RhoUerr1 = zeros(size(ppp));
Rhoerr2 = zeros(size(ppp));
RhoUerr2 = zeros(size(ppp));

%%Loop over ppp
for idx = 1:length(ppp)
    pp = ppp(idx);

    % Method 1: Use p close to 0 from the right
    jR = find(p>pp); jR = jR(1);
    WN = W(:,jR);
    v = exp(-abs(p(jR)));
    uN = real(WN/v);
    uu1 = uN(1:Nx*Ny);
    Rhoerr1(idx) = norm(uu1-uu);
end

%%%%method 1: use some p close to 0 from the right
pp=ppp(Rhoerr1==min(Rhoerr1));
jR = find(p>pp); jR = jR(1);
WN = W(:,jR);
v = exp(-abs(p(jR)));
uN = real(WN/v);
uN = real(WN/v);
uu1 = uN(1:Nx*Ny);

uu = reshape(uu,Nx,Ny);
uu = [zeros(1,Ny+2);[zeros(Nx,1),uu,zeros(Nx,1)];zeros(1,Ny+2)];
uu1 = reshape(uu1,Nx,Ny);
uu1 = [zeros(1,Ny+2);[zeros(Nx,1),uu1,zeros(Nx,1)];zeros(1,Ny+2)];

%% figure
[X, Y] = meshgrid(x, x);

figure('Position',[200,200,450,400]);
mesh(X,Y,uu,'edgecolor','k','linewidth',1.5);
view(30,45);
set(gca,'FontSize',15);
xlab=xlabel('$x_1$','FontSize',20);
set(xlab,'Interpreter','latex');
ylab=ylabel('$x_2$','FontSize',20);
set(ylab,'Interpreter','latex');
zlab=zlabel('$u$','FontSize',20);
set(zlab,'Interpreter','latex');
zlim([0,0.15]);
zticks([0,0.05,0.1,0.15]);
%title('Derivative of \rho with respect to x (Analytical)');
ax = gca;
ax.LineWidth = 1;
ax.XAxis.LineWidth = 1;
ax.YAxis.LineWidth = 1;
ax.TickLength = [0.02 0.02];
saveas(gca,'IMEX_Heat_II_HH_1.jpg');

figure('Position',[200,200,450,400]);
mesh(X,Y,uu1,'edgecolor','k','linewidth',1.5);
view(30,45);
set(gca,'FontSize',15);
xlab=xlabel('$x_1$','FontSize',20);
set(xlab,'Interpreter','latex');
ylab=ylabel('$x_2$','FontSize',20);
set(ylab,'Interpreter','latex');
zlab=zlabel('$u$','FontSize',20);
set(zlab,'Interpreter','latex');
zlim([0,0.15]);
zticks([0,0.05,0.1,0.15]);
%title('Derivative of \rho with respect to x (Analytical)');
ax = gca;
ax.LineWidth = 1;
ax.XAxis.LineWidth = 1;
ax.YAxis.LineWidth = 1;
ax.TickLength = [0.02 0.02];
saveas(gca,'IMEX_Heat_II_HH_2.jpg');
