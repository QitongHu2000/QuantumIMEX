function W = comW(p,Nx,Ne,de,cc,eta)
W = zeros(Nx,1);
for j = 2:Ne
    W = W+de*cc(:,j)*exp(-1i*eta(j)*p);
end
W = W+0.5*de*cc(:,1)*exp(-1i*eta(1)*p);
W = W+0.5*de*cc(:,Ne+1)*exp(-1i*eta(Ne+1)*p);
end