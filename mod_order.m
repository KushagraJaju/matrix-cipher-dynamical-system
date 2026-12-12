function m = mod_order(K, p, N)
%MOD_ORDER  Multiplicative order of K in GL(d,p), given a multiple N of the order
%   (for an irreducible characteristic polynomial of degree d, N = p^d - 1 works).
    I = eye(size(K, 1)); m = N;
    if ~isequal(mod_pow(K, N, p), I), error('mod_order:badN', 'K^N ~= I, N is not a multiple of the order.'); end
    for q = unique(factor(N))
        while mod(m, q) == 0 && isequal(mod_pow(K, m / q, p), I)
            m = m / q;
        end
    end
end
