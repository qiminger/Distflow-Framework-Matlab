function [output_linenum] = find_line_num(case_name,line_active,node1,node2)
%find_line_num Use case file and 2node ID to get branch ID
%   此处显示详细说明
line_node=case_name.branch(line_active,[1,2]);
for i=1:size(line_node,1)
    if (line_node(i,1)==node1 && line_node(i,2)==node2)||(line_node(i,1)==node2 && line_node(i,2)==node1)
    output_linenum=i;
    end
end
end

