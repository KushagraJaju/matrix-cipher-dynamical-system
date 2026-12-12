function [Mrec, ok] = decrypt_rounds(C, K, n, p, Mtrue)
%DECRYPT_ROUNDS  Undo n rounds with K^-1.
%   [Mrec, ok] = decrypt_rounds(C,K,n)         integer K with det +-1 -> exact; K^-1 integer.
%   [Mrec, ok] = decrypt_rounds(C,K,n,p)       over GF(p).
%   Optional Mtrue: ok = isequal(Mrec, Mtrue) (exact) or max error < 1e-8 (real K).
    if nargin < 4, p = []; end
    if ~isempty(p)
        Kinv = mod_inv(K, p); Mrec = mod(C, p);
        for r = 1:n, Mrec = mod(Mrec * Kinv, p); end
    elseif isequal(K, round(K))
        d = round(det(K));
        if abs(d) ~= 1, error('decrypt_rounds:notUnimodular', 'det(K)=%g, K^-1 is not an integer matrix.', d); end
        Kinv = round(inv(K));
        assert(isequal(K * Kinv, eye(size(K, 1))), 'Integer inverse check failed.');
        Mrec = C;
        for r = 1:n, Mrec = safe_mult(Mrec, Kinv); end
    else
        Kinv = inv(K); Mrec = C;
        for r = 1:n, Mrec = Mrec * Kinv; end
    end
    if nargin >= 5
        if isempty(p) && ~isequal(K, round(K))
            ok = max(abs(Mrec(:) - Mtrue(:))) < 1e-8;
        else
            ok = isequal(Mrec, mod_or_same(Mtrue, p));
        end
    else
        ok = [];
    end
end

function X = mod_or_same(X, p)
    if ~isempty(p), X = mod(X, p); end
end
