function Ainv = mod_inv(A, p)
%MOD_INV  Inverse of a square integer matrix over GF(p) (Gauss-Jordan). Errors if singular.
    n = size(A, 1); Aug = [mod(A, p), eye(n)];
    for c = 1:n
        r = find(Aug(c:n, c) ~= 0, 1);
        if isempty(r), error('mod_inv:singular', 'Matrix is singular mod %d.', p); end
        r = r + c - 1;
        Aug([c r], :) = Aug([r c], :);
        Aug(c, :) = mod(Aug(c, :) * mod_scalar_inv(Aug(c, c), p), p);
        for i = [1:c-1, c+1:n]
            Aug(i, :) = mod(Aug(i, :) - Aug(i, c) * Aug(c, :), p);
        end
    end
    Ainv = Aug(:, n+1:end);
end
