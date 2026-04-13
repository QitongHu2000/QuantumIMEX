clear all
clc
%parameter%parameter
eps = 10e-6;
T = 0.05; dt = 0.000002; Nt = T/dt;%时间变量t
Nx = 200; dx = 1/Nx;  %空间变量x
lamb = dt/dx;%小于1

%initial condition
xx = linspace(-1,1,Nx+2); %网格划分，一共Nx+2个点，包含-1和1
%example 1
u0 = zeros(1,Nx+2);v0 = zeros(1,Nx+2);
for k = 1:Nx+2
    if xx(k) <= 0
        u0(k) = 1;
        v0(k) = 1;
    else
        u0(k) = 0.5;
        v0(k) = 0.5;
    end
end
%example 2
%u0 = exp(xx); v0 = exp(xx);
U = u0(2:end-1)'; V = v0(2:end-1)';
UV = [U;V];%将所有变量整合起来

%boundary 
tmp1 = zeros(Nx,1);tmp1(1) = -u0(1);tmp1(end) = u0(end);
tmp4 = zeros(Nx,1);tmp4(1) = -v0(1);tmp4(end) = v0(end);

%matrix
Mh = diag(ones(Nx-1,1),1)-diag(ones(Nx-1,1),-1);
H =sparse([-(1/(2*eps*dx))*Mh-(1/eps^2)*eye(Nx),(1/eps^2)*eye(Nx);
        (1/eps^2)*eye(Nx),(1/(2*eps*dx))*Mh-(1/eps^2)*eye(Nx)]);
b = [-(1/(2*eps*dx))*tmp1;(1/(2*eps*dx))*tmp4]; 
%引入y，y恒为1
UV = [UV;1];
H = sparse([H,b;zeros(1,2*Nx),0]);
%对H进行分解
H1 = sparse((H+conj(H)')/2); %验证了H1的特征值都是负的，并且很小，可能和eps有关
H2 = sparse((H-conj(H)')/(2*1i));
%引入p
alpha = 10;
L = -5;R = 5; Np = 64; %L0 = -0.12,T_*=0.018
P = linspace(L,R,Np+1)';  %P暂且按兵不动
%初始值
w0 = [];
for l = 1:2*Nx+1
    for k = 1:Np
        if P(k) < 0
            w0 = [w0;exp(alpha*P(k))*UV(l)];
        else
            w0 = [w0;exp(-P(k))*UV(l)];
        end
    end
end
Mu = ((2*pi)/(R-L))*linspace(-Np/2,Np/2-1,Np);
Sp = ones(1,Np);  Sp(2:2:end) = -1;   Sp = diag(Sp);
nqp = log2(Np);
Fp = Sp*QFTmtx(nqp);%\Phi
iFp = iQFTmtx(nqp)*Sp;%inverse \Phi
Ip = speye(Np, Np);
Dmup = sparse(diag(Mu));%D_{\mu}
tw = kron(eye(2*Nx+1),iFp)*w0; %初始值
%薛定谔方程迭代
HH = sparse(kron(H1,Dmup) - kron(H2,Ip));
for j = 1:Nt
    j
    tw = (speye(size(HH,1),size(HH,2))+1i*dt*HH)\tw;
end
%复原u method 1
w = kron(eye(2*Nx+1),Fp)*tw;
pos = find(P>0);
pos = pos(1);
WW = reshape(w,[2*Nx+1,Np]);
W1 = WW(:,pos);
W2 = zeros(2*Nx,1);
for l = 1:2*Nx
    W2(l) = w((l-1)*Np+pos);
end
UV = exp(P(pos))*W;
U1 = UV(1:Nx);
V1 = UV(Nx+1:end);
rho1 = U1+V1;
j1 = (1/eps)*(U1-V1);
%复原u method 2
w = kron(eye(2*Nx+1),Fp)*tw;
pos = Np/2+1;

%无薛定谔化的数值解
U = u0(2:end-1)'; V = v0(2:end-1)';
UV = [U;V];%将所有变量整合起来

%boundary 
tmp1 = zeros(Nx,1);tmp1(1) = -u0(1);tmp1(end) = u0(end);
tmp4 = zeros(Nx,1);tmp4(1) = -v0(1);tmp4(end) = v0(end);

%matrix
Mh = diag(ones(Nx-1,1),1)-diag(ones(Nx-1,1),-1);
H =sparse([-(1/(2*eps*dx))*Mh-(1/eps^2)*eye(Nx),(1/eps^2)*eye(Nx);
        (1/eps^2)*eye(Nx),(1/(2*eps*dx))*Mh-(1/eps^2)*eye(Nx)]);
b = [-(1/(2*eps*dx))*tmp1;(1/(2*eps*dx))*tmp4]; 

%迭代
for k = 1:Nt 
    UV = (speye(2*Nx)-dt*H)\(UV+dt*b);
end
U2 = UV(1:Nx);
V2 = UV(Nx+1:end);
rho2 = U2+V2;
j2 = (1/eps)*(U2-V2);

% 比较薛定谔和无薛定谔
figure
plot(xx(2:end-1),U1)
hold on 
plot(xx(2:end-1),U2)
xlabel('xx')
ylabel('U')
legend('Shro','no-Shro')
figure
plot(xx(2:end-1),V1)
hold on
plot(xx(2:end-1),V2)
xlabel('xx')
ylabel('V')
legend('Shro','no-Shro')

% 
% [~,D] = eigs(H1);
% max(max(D))
% max(max(abs(D)))
% %%%%%%%比较薛定谔和无薛定谔
% figure
% plot(xx(2:end-1),rho1)
% hold on 
% plot(xx(2:end-1),rho2)
% xlabel('xx')
% ylabel('rho')
% legend('Shro','no-Shro')
% figure
% plot(xx(2:end-1),j1)
% hold on
% plot(xx(2:end-1),j2)
% xlabel('xx')
% ylabel('j')
% legend('Shro','no-Shro')
