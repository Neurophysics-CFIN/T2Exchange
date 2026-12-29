function ok = checkBound(label, computed, bound)
%CHECKBOUND  Check a statement of the form "below ..." made in the paper.
%
%   ok = util.checkBound(label, computed, bound)

ok = computed < bound;
status = {'DIFFERS','ok'};
fprintf('  %-52s computed %-26.3g paper < %-20.3g %s\n', label, computed, bound, status{ok+1});
end
