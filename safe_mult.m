function C = safe_mult(A, B)
%SAFE_MULT  Integer matrix product that is guaranteed exact in double precision.
%   Every partial sum of A*B is bounded by (max row-sum of |A|) * max|B|.
%   If that bound is below 2^53 the double result is exact; otherwise error.
    LIMIT = 2^53;
    bound = max(sum(abs(A), 2)) * max(abs(B(:)));
    if bound >= LIMIT
        error('safe_mult:overflow', ...
              'Integer arithmetic would leave the exact range of doubles (bound %.3g >= 2^53). Reduce n or entry size.', bound);
    end
    C = A * B;
end
