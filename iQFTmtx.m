function iF = iQFTmtx(nq)

N = 2^nq;
iF = sparse(1/sqrt(N)*dftmtx(N));