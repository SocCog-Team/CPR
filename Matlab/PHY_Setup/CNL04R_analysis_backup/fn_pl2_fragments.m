function frag = fn_pl2_fragments(dest_dir, pl2_fqn)
% FN_PL2_FRAGMENTS  Recording fragments of a PL2 file: start time and sample count
%   of every uninterrupted stretch of the recording, cached per session.
%
%   OmniPlex writes a PL2 in fragments whenever the recording starts after
%   t = 0 or pauses (rec080: one 100 ms pause after cycle 9). PL2Ad returns the
%   samples of all fragments concatenated, so every signal computed from them
%   needs these fragments to recover PL2 time (fn_pl2_fragment_time).
%
%   Source: the block index of the first recorded wideband (WB) channel. Each
%   data block has a start tick (InternalArray2) and a sample count
%   (InternalArray3); blocks that continue without a gap are merged. This reads
%   only the file index (< 1 s for a 37 GB file). If the index lacks these
%   arrays or they do not add up to the channel's sample count, the fragments
%   come from PL2Ad on that channel (.FragTs / .FragCounts; reads the channel).
%   Checked 2026-09-17 for 22 sessions against PL2AdTimeSpan reads around every
%   gap and against timestamps.mat: identical to < 0.1 ms.
%
%   INPUT
%     dest_dir   session output folder (cache: pl2_fragments.mat)
%     pl2_fqn    full path of the .pl2 file (not needed once cached)
%   OUTPUT
%     frag       struct: .FragTs [nF x 1] fragment start (s, PL2 clock),
%                .FragCounts [nF x 1] samples, .ADFreq (Hz), .gap_ms [nF-1 x 1]
%                pause before each later fragment, .channel, .source, .pl2
%
% Felix Schneider, CNL  (drafted with Claude)
%
% Version history
%   1.0  (2026-09-17)  Initial version.

cache = fullfile(dest_dir, 'pl2_fragments.mat');
if isfile(cache)
    S = load(cache, 'frag');   frag = S.frag;
    return
end
if ~isfile(pl2_fqn)
    error('fn_pl2_fragments:noPL2', ...
          'PL2 file %s not found: the neural time base needs its recording fragments.', pl2_fqn);
end
fn_addpath_plexon();
pl2 = PL2GetFileIndex(pl2_fqn);
a = [];
for k = 1:numel(pl2.AnalogChannels)
    c = pl2.AnalogChannels{k};
    if strcmp(c.SourceName, 'WB') && c.NumValues > 0; a = c; break; end
end
if isempty(a)
    error('fn_pl2_fragments:noWB', 'No recorded wideband channel in %s.', pl2_fqn);
end
tf = double(pl2.TimestampFrequency);   fs = double(a.SamplesPerSecond);

if all(isfield(a, {'InternalArray2', 'InternalArray3'})) && sum(double(a.InternalArray3)) == double(a.NumValues)
    t = double(a.InternalArray2(:));   n = double(a.InternalArray3(:));
    new = [true; abs(t(2:end) - (t(1:end-1) + n(1:end-1) * tf / fs)) > 0.5];   % > half a tick apart
    frag.FragTs     = t(new) / tf;
    frag.FragCounts = accumarray(cumsum(new), n);
    frag.source     = 'PL2 block index';
else
    ad = PL2Ad(pl2_fqn, a.Name);
    frag.FragTs     = double(ad.FragTs(:));
    frag.FragCounts = double(ad.FragCounts(:));
    frag.source     = 'PL2Ad';
end
frag.ADFreq  = fs;
frag.gap_ms  = 1e3 * (frag.FragTs(2:end) - frag.FragTs(1:end-1) - frag.FragCounts(1:end-1) / fs);
frag.channel = a.Name;
frag.pl2     = pl2_fqn;
save(cache, 'frag');
fprintf('  PL2 fragments (%s): %d, first sample at %.2f ms, pauses %s ms.\n', frag.source, ...
        numel(frag.FragTs), 1e3 * frag.FragTs(1), mat2str(round(frag.gap_ms', 1)));
end % fn_pl2_fragments
