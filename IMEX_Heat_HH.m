% Clear workspace
clc; clear; close all;

% Parameters
T = 0.1;
Nx = 16; x = linspace(0,1,Nx+2)';
dx = x(2) - x(1);
dt = 0.5*dx^2;
Nt = floor(T/dt);
T_a = Nt; dt_a = 10;
lambda1 = dt/(dx^2);

% Initial data
f0 = ones(Nx, 1); % Initialize f0

%系数矩阵
t = linspace(0, T, Nt); % 100 个均匀分布的点
a = 100./(t+1);
%a = ones(Nt,1);
a = flip(a);
A = diag(a);

%matrix
LL = diag(-2*ones(Nx, 1)) + diag(ones(Nx-1, 1), 1) + diag(ones(Nx-1, 1), -1);
P = diag(ones(Nx*Nt,1))-lambda1*kron(A,LL);
Q = kron(diag(ones(Nt-1,1),1),eye(Nx));
H = P-Q;
F = ones(Nx*Nt,1);
F((Nt-1)*Nx+1:end) = f0;

% Evolution loop
u0 = ones(Nx*Nt,1);
u = u0;
u_original=H\F;
uu_original=u_original(1:Nx);

for k = 1:floor(T_a/dt_a)*2
    k
    u = (eye(size(u,1))+dt_a*H)\(u + dt_a*F);
end

uu = u(1:Nx);
%figure
%plot(x(2:end-1),uu)

%% D-Sch
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Parameters
Np = 2^12; L = -1*Nx; R = 1*Nx;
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

    % % Method 2: Use numerical integration
    % j1 = jR+0;  j2 = jR+1; 
    % uN = 1/(exp(-p(j1))-exp(-p(j2)))*(W(:,j1)+W(:,j2))*dp/2; % integral
    % uu2 = uN(1:Nx);
    % Rhoerr2(idx) = norm(uu2-uu);
end

%%%%method 1: use some p close to 0 from the right
pp=ppp(Rhoerr1==min(Rhoerr1));
pp
jR = find(p>pp); jR = jR(1);
WN = W(:,jR);
v = exp(-abs(p(jR)));
uN = real(WN/v);
uN = real(WN/v);
uu1 = uN(1:Nx);

% %%%%method 2: use numerical integrationW1 = zeros(2*Nv*Nx+1,Np); 
% pp=ppp(Rhoerr2==min(Rhoerr2));
% jR = find(p>pp); jR = jR(1);
% j1 = jR+0;  j2 = jR+1; 
% uN = 1/(exp(-p(j1))-exp(-p(j2)))*(W(:,j1)+W(:,j2))*dp/2; % integral
% uu2 = uN(1:Nx);

%% plot
figure('Position',[200,200,450,400]);
plot(x,[0;uu_original;0],'k--','LineWidth', 2.5);
%hold on;
%plot(x(2:end-1),uu,'r--','LineWidth', 2);
hold on;
scatter(x,[0;uu1;0], 75, 'ko','filled');
set(gca,'FontSize',15);
%leg=legend('Without Schro', 'With Schro');
%set(leg,'Interpreter','latex');
xlab=xlabel('$x$','FontSize',20);
set(xlab,'Interpreter','latex');
ylab=ylabel('$u$','FontSize',20);
set(ylab,'Interpreter','latex');
xticks([0,0.5,1]);
yticks([-0.2,0.2,0.6,1,1.4]);
%title('Derivative of \rho with respect to x (Analytical)');
ax = gca;
ax.LineWidth = 1;
ax.XAxis.LineWidth = 1;
ax.YAxis.LineWidth = 1;
ax.TickLength = [0.02 0.02];
saveas(gca,'IMEX_Heat_HH.jpg');
