function y = mod_scalar_inv(a, p)
%MOD_SCALAR_INV  Inverse of a modulo prime p (Fermat), exact for p < 2^26.
    y = 1; base = mod(a, p); e = p - 2;
    while e > 0
        if mod(e, 2) == 1, y = mod(y * base, p); end
        base = mod(base * base, p); e = floor(e / 2);
    end
end
