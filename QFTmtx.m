function iF = QFTmtx(nq)

N = 2^nq;
iF = sparse(1/sqrt(N)*conj(dftmtx(N)));