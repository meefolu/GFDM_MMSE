function x = stream_randn(st, m, n)
%STREAM_RANDN  Standard normal draws from an isolated substream (MATLAB or Octave).
%
%   In MATLAB, st is a RandStream. GNU Octave has no RandStream, so there st is
%   a marker struct and the generator state was set when the substream was
%   requested; draws from one substream must then finish before the next is used.
    if isstruct(st)
        x = randn(m, n);
    else
        x = randn(st, m, n);
    end
end
