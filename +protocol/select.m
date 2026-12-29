function prot = select(prot, rows)
%SELECT  Keep some of the shells of a protocol.
%
%   prot = protocol.select(prot, rows)      rows : logical or index vector

prot = structfun(@(v) v(rows), prot, 'UniformOutput', false);
end
