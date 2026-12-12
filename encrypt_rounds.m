function C = encrypt_rounds(M, K, n, p)
%ENCRYPT_ROUNDS  C_n = M * K^n computed as n successive rounds C <- C*K.
%   encrypt_rounds(M,K,n)    integer K: exact arithmetic, asserts the 2^53 limit.
%   encrypt_rounds(M,K,n,p)  arithmetic in GF(p) (Hill-cipher style).
%   If K is not integer-valued, plain floating point is used (real-valued example).
    if nargin >= 4 && ~isempty(p)
        C = mod(M, p);
        for r = 1:n, C = mod(C * mod(K, p), p); end
    elseif isequal(K, round(K)) && isequal(M, round(M))
        C = M;
        for r = 1:n, C = safe_mult(C, K); end
    else
        C = M;
        for r = 1:n, C = C * K; end
    end
end
