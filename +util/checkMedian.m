function ok = checkMedian(label, samples, quoted, decimals)
%CHECKMEDIAN  Compare the median of a Monte Carlo sample with a quoted median.
%
%   ok = util.checkMedian(label, samples, quoted, decimals)
%
%   samples  : simulated values, one per noise realisation
%   quoted   : median given in the paper, from equally many other realisations
%   decimals : number of decimals to print
%   ok       : true if the two medians agree within their Monte Carlo error
%              (difference below 1.96*sqrt(2) bootstrap standard errors)

samples = samples(:);
n  = numel(samples);
se = std(median(samples(randi(n, n, 1000))));          % bootstrap standard error
ok = abs(median(samples) - quoted) < 1.96*sqrt(2)*se;

status = {'DIFFERS','ok'};
fprintf('  %-52s computed %+.*f +/- %-*.*f paper %-+22.*f %s\n', label, ...
    decimals, median(samples), 13, decimals+1, se, decimals, quoted, status{ok+1});
end
