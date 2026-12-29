function [prot, shellSet] = cortex()
%CORTEX  Cortical multi-echo protocol of Lee et al. (ISMRM 2024, abstract 3468).
%
%   [prot, shellSet] = protocol.cortex()
%
%   prot : column vectors with one row per shell,
%          .b (ms/um^2), .Delta, .delta and .te (ms)
%   shellSet : 'A', 'B' or 'C' for each shell. A and B share te = 54 ms.

bLong  = [1 2.3 3.5 4.8 6.5 11 17.5]';
bShort = bLong(1:5);

prot.b     = [bLong;        bShort;       bShort      ];
prot.Delta = [30*ones(7,1); 13*ones(5,1); 13*ones(5,1)];
prot.delta =  6*ones(17,1);
prot.te    = [54*ones(7,1); 54*ones(5,1); 37*ones(5,1)];
shellSet   = [repmat('A',7,1); repmat('B',5,1); repmat('C',5,1)];
end
