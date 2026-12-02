function t_pl2 = fn_pl2_fragment_time(t_local_s, frag)
% FN_PL2_FRAGMENT_TIME  Map a time on the concatenated-sample clock to PL2 time.
%
%   PL2Ad returns the samples of all recording fragments concatenated (.Values),
%   so a signal computed from them (wideband, MUAe envelope, MUAt crossings,
%   sorted spikes) has a local clock t_local = (sample - 1) / fs that ignores
%   (a) the start time of the first fragment and (b) every pause between
%   fragments. From a pause on, t_local runs early by the summed pause length,
%   and MWorks events land late in the neural data (rec080: one 100 ms pause
%   after cycle 9 -> onset responses at -30 ms). The MWorks sync affine
%   (MW_getSyncParam) is fitted on PL2 event times, which are absolute, so the
%   neural clock has to be converted to PL2 time before the affine.
%
%   t_pl2 = t_local + FragTs(f) - N_before(f) / fs, f = fragment of the sample
%
%   INPUT
%     t_local_s  [any size]  time on the concatenated-sample clock (s)
%     frag       struct      (fn_pl2_fragments) .FragTs [nF x 1] fragment start (s), .FragCounts
%                            [nF x 1] samples per fragment, .ADFreq (Hz)
%                            (as in the PL2Ad output)
%   OUTPUT
%     t_pl2      same size   PL2 time (s)
%
% Felix Schneider, CNL  (drafted with Claude)
%
% Version history
%   1.0  (2026-09-17)  Initial version.

ts = double(frag.FragTs(:));   n = double(frag.FragCounts(:));   fs = double(frag.ADFreq);
start_local = [0; cumsum(n(1:end-1))] / fs;           % local start of each fragment
f = discretize(double(t_local_s), [start_local; Inf]);
f(isnan(f)) = 1;                                       % t < 0 (cannot occur for samples)
t_pl2 = double(t_local_s) + reshape(ts(f) - start_local(f), size(t_local_s));
end % fn_pl2_fragment_time
