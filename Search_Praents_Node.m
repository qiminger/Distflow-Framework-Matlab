function [progeny_Matric] = Search_Praents_Node(Y1,ref)
%Search_Praents_Node Find the relationship with node connection
% 通过节点导纳矩阵，计算得到  
%写的很一般，只是能实现功能。输出了子节点矩阵，横轴是父代，纵轴是子代
connection=zeros(size(Y1));
for i=1:size(Y1,1)
    for j=1:size(Y1,2)
        if Y1(i,j)~=0&&i~=j
            connection(i,j)=1;
        end
    end
end
all_ready_searched=[];
all_ready_searched=[all_ready_searched,ref];
progeny_Matric=zeros(size(connection)); %line:parent    column:progeny

node_find=find(connection(ref,:)~=0);
progeny_Matric(ref,node_find)=1;
Newfind=node_find;
all_ready_searched=[all_ready_searched,node_find];
while size(all_ready_searched,2)<size(Y1,1)
    node_find=Newfind;
    Newfind=[];
    for i=1:length(node_find)
        temp_node_find=find(connection(node_find(1,i),:)~=0);
        for j=1:length(temp_node_find)
            if ~ismember(temp_node_find(1,j),all_ready_searched)
                all_ready_searched=[all_ready_searched,temp_node_find(1,j)];
                Newfind=[Newfind,temp_node_find(1,j)];
                progeny_Matric(node_find(1,i),temp_node_find(1,j))=1;
            end
        end
    end
end
end

