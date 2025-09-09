function Result = Distflow_SOCP_opf(mpc, varargin, Objective_Info)
% Build_Constraint Build_Constraint for CPLEX & Solve the optimization Problem
% SOCP in Disflow 11-06-2023

%% 参数设置
define_constants;
[baseMVA, bus, gen, branch, gencost] = loadcase(mpc);
[i2e, bus, gen, branch] = ext2int(bus, gen, branch);
[ref, pv, pq] = bustypes(bus, gen); % reference bus index
Voltage_Tatget = (ones(size(pq,1),1).*bus(1,10)); % 电压真实值

br = find(branch(:, BR_STATUS));            %% in-service branches
br = find(branch(:, BR_STATUS));            %% in-service branches
no =bus(:,1);

nb = size(bus, 1);          % number of buses
nl = size(branch, 1);       % number of lines
ng = size(gen, 1);          % number of gens

Pd = bus(:, PD);              % bus load (MVA)
Qd = bus(:, QD);
Fmax = branch(:, RATE_A);                       % branch flow limit (MVA)
Vmin = bus(:, VMIN);                            % minimum voltage magnitude (p.u.)
Vmax = bus(:, VMAX);                            % maximum voltage magnitude (p.u.)
Sgmin = gen(:, PMIN) + 1i * gen(:, QMIN);       % gen max. power output (MVA)
Sgmax = gen(:, PMAX) + 1i * gen(:, QMAX);       % gen max. power output (MVA)
C2 = gencost(:, COST);                          % gen injection cost ($/MWh^2)
C1 = gencost(:, COST + 1);                      % gen injection cost ($/MWh)
C0 = gencost(:, COST + 2);                      % gen injection cost ($/h)

% 节点-支路关联矩阵和节点导纳矩阵
gbus = gen(:, GEN_BUS);
Cg = sparse(gbus, (1:ng)', 1, nb, ng);

f = branch(:, F_BUS);
t = branch(:, T_BUS);
i = [(1:nl)'; (1:nl)'];             % element k, j is -1 if branch k connects "to" bus j
Cft = sparse(i, [f; t], [ones(nl, 1); -ones(nl, 1)], nl, nb);
Ctf = sparse(i, [t; f], [ones(nl, 1); -ones(nl, 1)], nl, nb);

[Ybus, Yf, Yt] = makeYbus(baseMVA, bus, branch);
Gbus = real(Ybus);
Bbus = imag(Ybus);
%progeny_Matric 来查找下游节点 ID 和反向节点 ID；
[progeny_Matric] = Search_Praents_Node(Ybus,ref);

% 单位换算
% -------- unit conversion --------- %
Pd = Pd / baseMVA;
Qd = Qd / baseMVA;
Fmax = Fmax / baseMVA;          % p.u.
Sgmin = Sgmin / baseMVA;        % p.u.
Sgmax = Sgmax / baseMVA;        % p.u.
C2 = C2 * (baseMVA^2);          % $/h
C1 = C1 * baseMVA;              % $/h

%% 更改数据格式
% casename=Trans_Standard_to_Real_Value(casename_NR);
R_ij=zeros(size(bus,1),size(bus,1));
X_ij=R_ij;
for i=1:size(branch,1)
    R_ij(branch(i,1),branch(i,2))=branch(i,3);
    R_ij(branch(i,2),branch(i,1))=branch(i,3);
    X_ij(branch(i,1),branch(i,2))=branch(i,4);
    X_ij(branch(i,2),branch(i,1))=branch(i,4);
end
Rline=zeros(nl,1); %To record the Branch resistance in the Branch Number 要在分支机构编号中记录线路矩阵的电阻
Xline=zeros(nl,1);

%% 定义变量
v_square = sdpvar(nb,1,'full'); %square of Node Voltage
i_square = sdpvar(nl,1,'full'); %square of branch I
Pbus = sdpvar(nb,1, 'full');
Qbus = sdpvar(nb,1, 'full');
Pg = sdpvar(ng, 1, 'full');
Qg = sdpvar(ng, 1, 'full');
Pline = sdpvar(nl,1,'full'); %Active power flow in barnch
Qline = sdpvar(nl,1,'full'); %Reactive power flow in barnch
PL = sparse([f;t],[t;f],[Pline;Pline],nb,nb);
QL = sparse([f;t],[t;f],[Qline;Qline],nb,nb);

%% Build the Constraint
Constraint=[];

%% (1)Distflow Constraint
%% (1.1)节点功率平衡等式约束
Constraint = [Constraint; Pbus + Pd - Cg * Pg == 0];
Constraint = [Constraint; Qbus + Qd - Cg * Qg == 0];

%% (1.2)节点注入与支路功率的线性等式约束
Corrlbranchij=SearchNodeConnection(f,t,ref); %获取每个节点对应的支路信息
SumCorrlBranchACP(ref,1) = sum(PL(ref,Corrlbranchij(:,2)));
SumCorrlBranchACQ(ref,1) = sum(QL(ref,Corrlbranchij(:,2)));
SumGii(1,ref)=sum(Gbus(ref,:));
SumBii(1,ref)=-sum(Bbus(ref,:));
Constraint=[Constraint,Pbus(ref)==SumCorrlBranchACP(ref)+v_square(ref)*SumGii(ref)];
Constraint=[Constraint,Qbus(ref)==SumCorrlBranchACQ(ref)+v_square(ref)*SumBii(ref)];

%% (1.3) 机组出力上下限不等式约束 （以网损最小化为目标不需要此约束集）
Constraint = [Constraint; real(Sgmin) <= Pg <= real(Sgmax)];
Constraint = [Constraint; imag(Sgmin) <= Qg <= imag(Sgmax)];

for i=1:nb
    if i~=ref
        temp_progeny_node=find(progeny_Matric(i,:)==1);%节点i的下游节点编号矩阵
        Down_stream_line_ID=zeros(size(temp_progeny_node));
        node_now=i;
        for j=1:size(temp_progeny_node,2)
            node_down=temp_progeny_node(1,j);
            Down_stream_line_ID(1,j) = find_line_num(mpc,br,node_now,node_down);% 以节点i为首节点的线路编号
        end
        node_up=find(progeny_Matric(:,i)==1);%%节点i的上游节点编号
        Up_stream_line_ID= find_line_num(mpc,br,node_up,node_now);% 以节点i为末节点的线路编号
        %% （1.4）Branch Flow Constraint 支路功率等式约束
        Constraint=[Constraint;sum(Pline(Down_stream_line_ID,1))==...
            Pline(Up_stream_line_ID,1)-R_ij(node_up,node_now)*i_square(Up_stream_line_ID,1) + Pbus(node_now,1)];
        Constraint=[Constraint;sum(Qline(Down_stream_line_ID,1))==...
            Qline(Up_stream_line_ID,1)-X_ij(node_up,node_now)*i_square(Up_stream_line_ID,1) + Qbus(node_now,1)];
        
        %% （1.5）SOCP Current-Voltage_Power Constraint  SOCP约束 对于LinearDistflow不存在这个约束
        %% 将c参数化就不用二阶锥松弛了直接变为线性约束 具体方法可以有很多：惩罚性线性回归、多项式回归、高斯回归
        Constraint=[Constraint;norm([2*Pline(Up_stream_line_ID,1);2*Qline(Up_stream_line_ID,1);(v_square(node_up,1)-i_square(Up_stream_line_ID,1))],2)...
            <= i_square(Up_stream_line_ID,1)+v_square(node_up,1)];
        
        %% （1.6）Branch Voltage Constraint 电压等式约束 对于LinearDistflow，这个约束忽略了(r^2+x^2)*l^2这一项
        Constraint=[Constraint;v_square(node_now,1)==v_square(node_up,1)-2*(R_ij(node_up,node_now)*Pline(Up_stream_line_ID,1)+X_ij(node_up,node_now)*Qline(Up_stream_line_ID,1))...
            +(R_ij(node_up,node_now)^2+X_ij(node_up,node_now)^2)*i_square(Up_stream_line_ID,1)];
        
        %% （1.7）Branch Current Square Constraint
        Constraint=[Constraint;i_square(Up_stream_line_ID,1)>=0];
        Rline(Up_stream_line_ID)=R_ij(node_up,node_now);
        Xline(Up_stream_line_ID)=X_ij(node_up,node_now);
    end
end

%% (2)Voltage Constraint (%!!!! No Transformer is considerd in the Branch ,so the Voltage) 电压幅值不等式约束
Constraint=[Constraint; Vmin.^2 <= v_square <= Vmax.^2];
%Constraint=[Constraint;v_square(i,1)==(bus(1,10))^2];

%% CPLEX Optimization & Objective inside
%% Second-order cone relaxation: Here Must Containing the item "i_square"
switch Objective_Info.Objective
    case 'Min Adjustment' %最小调整量
        switch Objective_Info.Opt_Variable
            case 'Reactive_Power'
                objective=sum(abs(PV_Q-PVinverter_Q)); %
            case 'Active_Power'
                objective=sum(abs(PV_P-PVinverter_P)); %
        end
    case 'Min Loss'% 网损最小
        objective=sum(Rline.*i_square)* baseMVA;
        %objective=sum(((Pline).^2+(Qline).^2)./(v_square(Up_stream_line_ID,1)/casename_NR.bus(1,10).^2).*Rline);
    case 'Hybrid' % 混合12 网损最小+无功最小调整量
        objective=0.95*sum(Rline.*i_square)+0.05*sum(abs(PV_Q-PVinverter_Q));
    case 'Min_Voltage_deviation_rate'%最小电压偏差率
        objective=sum(abs(Voltage_Tatget.^2-v_square(pq)));
    case 'Min_VDR_and_Min_Adj'% 混合14 最小电压偏差率+无功最小调整量
        objective=0.5*sum(abs(Voltage_Tatget.^2-v_square(pq)))+0.5*sum(abs(PV_Q-PVinverter_Q));
    case 'DG_Consumption' %DG消纳
        objective=-sum(abs(PV_P));
    case 'Pg_min'
        objective = C2' * (Pg.^2) + C1' * Pg + ones(ng, 1)' * C0;
end

options = sdpsettings('solver','gurobi','verbose',0);%gurobi ipopt
varargout=optimize(Constraint,objective,options);
varargout.info

%% Test the Satisfacation of Constraint
% Test_The_Constraint_Satisfacation(node_test,progeny_Matric);  % Don't run the function here, go inside and run it by hand
%% Output Structure
Result.Pg = value(Pg)* baseMVA;
Result.obj = value(objective);

Result.u_square=value(v_square);
Result.Vm=sqrt(value(v_square));

Result.Pbus=value(Pbus)* baseMVA;
Result.Qbus=value(Qbus)* baseMVA;

Result.i_square=value(i_square);
Result.i_m=sqrt(value(i_square));

Result.Pline=value(Pline)* baseMVA;
Result.Qline=value(Qline)* baseMVA;

Result.Ploss=Rline.*value(i_square)* baseMVA;
Result.Qloss=Xline.*value(i_square)* baseMVA;
%Result.Ploss=sum(((Result.Pline).^2+(Result.Qline).^2)./(value(v_square(1:end-1,1))).*Rline)/ baseMVA;

Result.DLMP = dual(Constraint(1));   % lmp($/MWh)
disp('done');
end