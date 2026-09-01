 function FF = TruthTable_del_n_temp(F,nv,varF,p, node,v)
 % node to delete
 
 % David Murrugarra; May 15, 2014

n = length(nv); 
FF = F;

k = 0;
for i = 1 : n
    for j = 1 : nv(i) 
        % for each i, there is only one arrow: node->i
        if varF(j,i) == node
%             disp([j i])
            k = k+1;
            % delete arrow node->i and set it equal to v
            TT = TruthTable_del_a_temp(F,nv,varF,p,node,i,v);
%             disp(TT(:,i))
            FF(:,i) = TT(:,i);
            break
        end
%         disp(j)
    end
end
% disp(k)
% FF(1:p^(nv(node)),node) = -1*ones(p^(nv(node)),1);
% fill column of deleted node with v's
FF(1:p^(nv(node)),node) = v*ones(p^(nv(node)),1);
% FF(1:p^(nv(node)),node) = zeros(p^(nv(node)),1);
% FF(1:2,node) = [0 0]'; 
% FF(1,node) = 0;
% nv1 = nv;
% nv1(node) = nv(node)-1;
% varF1 = varF;
% varF1(node)
 end 
 
 