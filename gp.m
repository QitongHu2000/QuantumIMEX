function g = gp(p)
L = length(p);
g = zeros(size(p));
for j = 1:L
if p(j)>-1 && p(j) < 0
    g(j) = (-3+3*exp(-1))*p(j)^3+(-5+4*exp(-1))*p(j)^2-p(j)+1;
else
    g(j) = exp(-abs(p(j)));
end
end
end
