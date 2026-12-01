function P = sim_outage(snr, phi)
%SIM_OUTAGE Empirical outage probability Pr(phi > snr) for each snr value.
phi = sort(phi(:));
P = 1 - arrayfun(@(s) find_le(phi, s), snr(:).') / numel(phi);
end

function c = find_le(x, s)
% number of sorted samples x <= s
lo = 0; hi = numel(x);
while lo < hi
    mid = floor((lo + hi + 1) / 2);
    if x(mid) <= s, lo = mid; else, hi = mid - 1; end
end
c = lo;
end
