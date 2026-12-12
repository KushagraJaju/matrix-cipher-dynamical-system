function info = check_key_mod(K, p)
%CHECK_KEY_MOD  Structure report for a key over GF(p), d = 3 or general d.
%   Fields: detK (mod p), invertible, has_eigval_in_Fp (some lambda in GF(p) is a root of det(K-lambda I)),
%           order (if d<=4 and charpoly irreducible-style bound p^d-1 applies), fixed_coord, mix_n.
    d = size(K, 1); K = mod(K, p);
    info.detK = mod_det(K, p); info.invertible = info.detK ~= 0;
    info.has_eigval_in_Fp = false; info.eigvals_in_Fp = [];
    for x = 0:p-1
        if mod_det(K - x * eye(d), p) == 0
            info.has_eigval_in_Fp = true; info.eigvals_in_Fp(end+1) = x; %#ok<AGROW>
        end
    end
    fx = false;
    for i = 1:d
        c = K(:, i); c(i) = 0; r = K(i, :); r(i) = 0;
        if all(c == 0) || all(r == 0), fx = true; end
    end
    info.fixed_coord = fx;
    info.mix_n = NaN; P = eye(d);
    for n = 1:12
        P = mod(P * K, p);
        if all(P(:) ~= 0), info.mix_n = n; break; end
    end
    info.order = NaN;
    if ~info.has_eigval_in_Fp && d <= 4
        try, info.order = mod_order(K, p, p^d - 1); catch, end
    end
end
