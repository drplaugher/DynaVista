function [FndAttr, AttrFreq] = AttrSearch(nins,n,Natt,My, Attrs)

% nins - number of initializations
% n - number of nodes/genes
% Natt - number of attractors
% My - matrix of cells containing outputs of SDDS_sim
% SM_attr - attractors found using stable motifs





% potential attractor-- last entry of My
Pattr=NaN(nins,n);
for k=1:nins
    Pattr(k,:)=My{k,1}(end,:);
end

AttrsNew=Attrs'; % transposes Stable Motifs attractors to rows


% finds non-oscillating entries of SM attractors-- stores in cell
NonOsc =cell(1,Natt);
for i=1:Natt 
    NonOsc{i} = find(Attrs(:,i)~=-1);
end


% computes hamming distance based on non-osc entries
A=cell(nins,Natt);
sumA=NaN(nins, Natt);
FndAttr=NaN(nins,Natt); %Found attractor
for k= 1:nins
    for i=1:Natt
        for j=1:length(NonOsc{1,i}) % goes to length of non-osc vector in NonOsc cell
            % compares k-th Pot. Att. to SM att. (piecewise)
            A{k,i}(j,1)=abs(Pattr(k,NonOsc{1,i}(j,1))-AttrsNew(i,NonOsc{1,i}(j,1))); 
        end
        sumA(k,i)=sum(A{k,i}); %gives hamming distances
        if sumA(k,i)==0 % hamming dist ==0
            FndAttr(k,i)=1;
        else
            FndAttr(k,i)=0;
        end
    end
end

AttrFreq = sum(FndAttr); % Attractor frequencies

end