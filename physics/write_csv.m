function write_csv(T, filepath)
%WRITE_CSV  Write a struct of numeric column vectors to CSV at full precision.
    f = fieldnames(T);
    fid = fopen(filepath, 'w');
    assert(fid ~= -1, 'write_csv:Open', 'Cannot open %s', filepath);
    fprintf(fid, '%s\n', strjoin(f', ','));
    M = zeros(numel(T.(f{1})), numel(f));
    for k = 1:numel(f)
        M(:, k) = T.(f{k})(:);
    end
    fmt = [repmat('%.12g,', 1, numel(f) - 1) '%.12g\n'];
    fprintf(fid, fmt, M.');
    fclose(fid);
end
