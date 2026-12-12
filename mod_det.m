function d = mod_det(A, p)
%MOD_DET  Determinant of integer matrix A over GF(p), p prime.
    A = mod(A, p); n = size(A, 1); d = 1;
    for c = 1:n
        r = find(A(c:n, c) ~= 0, 1);
        if isempty(r), d = 0; return; end
        r = r + c - 1;
        if r ~= c, A([c r], :) = A([r c], :); d = mod(-d, p); end
        d = mod(d * A(c, c), p);
        inv_piv = mod_scalar_inv(A(c, c), p);
        for i = c+1:n
            f = mod(A(i, c) * inv_piv, p);
            A(i, :) = mod(A(i, :) - f * A(c, :), p);
        end
    end
end
