function R = mod_pow(K, n, p)
%MOD_POW  K^n over GF(p) by square-and-multiply. Exact for p < ~2^24 and size < 100.
    R = eye(size(K, 1)); B = mod(K, p);
    while n > 0
        if mod(n, 2) == 1, R = mod(R * B, p); end
        B = mod(B * B, p); n = floor(n / 2);
    end
end
