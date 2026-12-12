\\ Verify a centered-search lattice from the certified integer rows.
default(recover, 0); \\ A failed check stops gp with exit status 1.
centered_lattice_length_bits(rows, logs, scale_bits) = {
    my(scale=2^scale_bits, dimension=logs+2, A=rows~);
    if(denominator(A)!=1 || matsize(A)!=[dimension,dimension] || A[1..logs,1..logs]!=matid(logs)
        || A[1..logs,logs+1..dimension]!=matrix(logs,2)
        || A[logs+1..dimension,logs+1..dimension]!=scale*matid(2),error("Invalid lattice matrix"));
    my(T=qflll(A),B=A*T,G=B~*B);
    if(abs(matdet(T))!=1,error("LLL did not preserve the integer lattice"));
    my(previous=1,lower=2*scale_bits);
    for(j=1,dimension,
        my(d=matdet(G[1..j,1..j]),q=d\previous);
        if(q<=0,error("Nonpositive Gram quotient"));
        lower=min(lower,logint(q,2)\2);
        previous=d;
    );
    lower;
};
