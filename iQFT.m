function psi = iQFT(phi)
%iQFT computes the inverse quantuam Fourier transform of state |phi>, where 
% |phi> is represented by vector form.
% phi is of length N = 2^nq, where nq is the number of qubits

if issparse(phi), phi = full(phi); end

N = size(phi,1);
psi = 1/sqrt(N)*fft(phi);
