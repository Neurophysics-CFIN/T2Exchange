function ok = checkValue(label, computed, quoted, decimals)
%CHECKVALUE  Print a computed value next to the value quoted in the paper.
%
%   ok = util.checkValue(label, computed, quoted, decimals)
%
%   computed, quoted : scalars or vectors of the same length
%   decimals         : number of decimals quoted in the paper
%   ok               : true if the computed values round to the quoted ones

computed = computed(:)';  quoted = quoted(:)';
ok = all(abs(round(computed, decimals) - quoted) < 0.1*10^-decimals);

fmt    = sprintf('%%.%df ', decimals);
status = {'DIFFERS','ok'};
fprintf('  %-52s computed %-26s paper %-22s %s\n', label, ...
    sprintf(fmt, computed), sprintf(fmt, quoted), status{ok+1});
end
