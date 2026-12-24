function T = make_tbl(M, names)
%MAKE_TBL  Struct of column vectors (portable replacement for array2table).
    assert(size(M, 2) == numel(names), 'make_tbl:Size', 'Column count mismatch.');
    T = struct();
    for k = 1:numel(names)
        T.(names{k}) = M(:, k);
    end
end
