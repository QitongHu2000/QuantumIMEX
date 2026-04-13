% Clear workspace
clc; clear; close all;

eps1 = 1e-12;T = 0.5;
Nx = 16; x = linspace(0, 1, Nx+2)';
dx = x(2)-x(1);
dt = dx;
Nt = floor(T/dt);
T_a = (Nx^2); dt_a = 2;%0.1在12个点可以%2时1e-8可以%3时e-2可以
lambda1 = dt/dx;

% Initial data
f0 = ones(Nx, 1); % Initialize f0
r0 = (1/2)*(f0+f0);
j0 = (1/(2*eps1))*(f0-f0);

%matrix
Mh = diag(ones(Nx-1,1),1) - diag(ones(Nx-1,1),-1);
Lh = diag(-2*ones(Nx, 1)) + diag(ones(Nx-1, 1), 1) + diag(ones(Nx-1, 1), -1);
b1 = zeros(Nx,1);
b2 = zeros(Nx,1);
c1 = zeros(Nx,1);
c2 = zeros(Nx,1);
t = linspace(0, T, Nt);
%a = -0.5*t-0.25*ones(Nt,1);%目前可以运行的版本
a = 0.5*t+0.25*ones(Nt,1);
a = flip(a);
hP = zeros(2*Nt*Nx);
hb = zeros(2*Nt*Nx,1);
% 在对应位置填充随机块
for idx = 0:Nt-1
    row = 2*idx*Nx;
    col = 2*idx*Nx;
    hP(row+1:row+2*Nx, col+1:col+2*Nx) = [[eye(Nx),zeros(Nx)*dx];[(0.5*dt*a(idx+1)/eps1-0.5*lambda1)*Mh*eps1/dx,(1+dt/eps1)*eye(Nx)*eps1*dx/dx]];
    hb(row+1:row+2*Nx) = [0.5*lambda1*(b1-c2);(-0.5*lambda1*(b2-c1)-0.5*lambda1*(a(idx+1)-eps1)/eps1*b2)*eps1/dx];%这个边界有问题
end
%matrix
Q = [[eye(Nx)+0.5*lambda1*Lh,-0.5*lambda1*Mh*dx];[-0.5*lambda1*Mh*eps1/dx,(eye(Nx)+0.5*lambda1*Lh)*eps1*dx/dx]];
H = (hP-kron(diag(ones(Nt-1,1),1),Q));
F = zeros(2*Nx*Nt,1);
F((Nt-1)*2*Nx+1:end) = Q*[r0;j0];
F = (F+hb);

% Evolution loop
u_original=H\F;
uu_original=u_original(1:Nx);
vv_original=u_original(Nx+1:2*Nx)*dx;
u0 = ones(2*Nx*Nt,1);
u = u0;
for k = 1:floor(T_a/dt_a)
    k
    u = (eye(size(u,1))+dt_a*H)\(u + dt_a*F);
end
uu = u(1:Nx);
vv = u(Nx+1:2*Nx)*dx;

%% D-Sch
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameters
Np = 2^8; L = -Nx; R = 3*Nx;
p = linspace(L,R,Np+1)';  dp = p(2)-p(1);

%%QFT matrix
nqp = log2(Np);
mup = 2*pi*(-Np/2:Np/2-1)/(R-L); mup=mup';
Sp = ones(1,Np);  Sp(2:2:end) = -1;   Sp = diag(Sp);
Fp = Sp*QFTmtx(nqp);    iFp = iQFTmtx(nqp)*Sp;
ep = p;  ep(ep<0) = ep(ep<0);
%%%%%
delta_ = 10*Nx;
UY = [u0; delta_];
F = F/delta_;
%%%%%%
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

% Construct HD using sparse matrices
Dmup = spdiags(mup, 0, Np, Np);  % Diagonal matrix of eta
HD = kron(Dmup, H1) - kron(speye(Np), H2);  % Sparse Kronecker product

% Time evolution loop
c = c0;  % Initialize c
for kk = 1:floor(T_a/dt_a)/5.5
    kk
    c = (speye(size(HD))+1i*dt_a*HD)\c;
end

%%Grid values
C = reshape(c,length(u0)+1,Np)';
W = real(Fp*C*(Ix'));
W = W';

%% Numerical solutions recovered by two formulas 
dp1 = 0.01;
ppp=-1:dp1:R-1;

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
    uu1 = uN(1:Nx);
    Rhoerr1(idx) = norm(uu1-uu_original);

    % Method 2: Use numerical integration
    j1 = jR+0;  j2 = jR+1; 
    uN = 1/(exp(-p(j1))-exp(-p(j2)))*(W(:,j1)+W(:,j2))*dp/2; % integral
    uu2 = uN(1:Nx);
    Rhoerr2(idx) = norm(uu2-uu_original);
end

%% %%method 1: use some p close to 0 from the right
pp=ppp(Rhoerr1==min(Rhoerr1));
jR = find(p>pp); jR = jR(1);
WN = W(:,jR);
v = exp(-abs(p(jR)));
uN = real(WN/v);
uu1 = uN(1:Nx);
vv1 = uN(Nx+1:2*Nx)*dx;

% %%%%method 2: use numerical integrationW1 = zeros(2*Nv*Nx+1,Np);
pp=ppp(Rhoerr2==min(Rhoerr2));
j1 = jR+0;  j2 = jR+1;
uN = 1/(exp(-p(j1))-exp(-p(j2)))*(W(:,j1)+W(:,j2))*dp/2; % integral
uu2 = uN(1:Nx);
vv2 = uN(Nx+1:2*Nx)*dx;

%% plot
figure('Position',[200,200,450,400]);
plot(x,[0;uu_original;0],'k--','LineWidth', 3);
hold on 
scatter(x,[0;uu1;0], 200, 'ko','filled');
set(gca,'FontSize',15);
%leg=legend('Without Schro', 'With Schro');
%set(leg,'Interpreter','latex');
xlab=xlabel('$x$','FontSize',20);
set(xlab,'Interpreter','latex');
ylab=ylabel('$u$','FontSize',20);
set(ylab,'Interpreter','latex');
xticks([0,0.5,1]);
ylim([0,1.1]);
%yticks([0,0.2,0.4,0.6])
%title('Derivative of \rho with respect to x (Analytical)');
ax = gca;
ax.LineWidth = 1;
ax.XAxis.LineWidth = 1;
ax.YAxis.LineWidth = 1;
ax.TickLength = [0.02 0.02];
saveas(gca,'IMEX_Tele_HH_eps6_1_2026323.jpg');

%%plot
figure('Position',[200,200,450,400]);
plot(x,[0;vv_original;0],'k--','LineWidth', 3);
hold on 
scatter(x,[0;vv1;0], 200, 'ko','filled');
set(gca,'FontSize',15);
%leg=legend('Without Schro', 'With Schro');
%set(leg,'Interpreter','latex');
xlab=xlabel('$x$','FontSize',20);
set(xlab,'Interpreter','latex');
ylab=ylabel('$v$','FontSize',20);
set(ylab,'Interpreter','latex');
xticks([0,0.5,1]);
ylim([-0.075,0.075]);
%yticks([0.99,1,1.01,1.02]);
%title('Derivative of \rho with respect to x (Analytical)');
ax = gca;
ax.LineWidth = 1;
ax.XAxis.LineWidth = 1;
ax.YAxis.LineWidth = 1;
ax.TickLength = [0.02 0.02];
saveas(gca,'IMEX_Tele_HH_eps6.jpg');
%%
% Compute eigenvalues (largest and smallest real parts)
e_largest = eigs(H1, 6, 'largestreal')
e_smallest = eigs(H1, 6, 'smallestreal')