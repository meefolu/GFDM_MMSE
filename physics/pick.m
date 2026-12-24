function S = pick(T, mask)
%PICK  Select rows of a struct of column vectors.
    f = fieldnames(T);
    S = struct();
    for k = 1:numel(f)
        c = T.(f{k});
        S.(f{k}) = c(mask);
    end
end
