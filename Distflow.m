%% Test OPF with different methods
%  11-13-2023
clc; clear; close all;

%% 导入系统数据
define_constants;
mpc = loadcase('dist_opf_case33_ieee');%dist_opf_case33_ieee trans_opf_case39_ieee trans_opf_case_rts79
mpopt = mpoption( 'out.all', 0);%, 'opf.ac.solver', 'ipopt'

%% 设置参数(Distflow)
Type = 7; Variable = 1;
Device_Info = Init_Device(Type,Variable);

% %% MATPOWER Solutions
% %DCOPF
% % tic
% % mpopt_base = mpoption( 'out.all', 0, 'opf.dc.solver', 'gurobi');%
% % dc_results = rundcopf(mpc, mpopt_base);
% % Sbus_dc = makeSbus(dc_results.baseMVA, dc_results.bus, dc_results.gen);
% % obj1_dc = dc_results.f;
% % loss_dc = sum(get_losses(ac_results.baseMVA, ac_results.bus, ac_results.branch));
% % lmp_dc= dc_results.bus(:,14);
% % toc
% %
% % ACOPF
% tic
% ac_results = runopf(mpc, mpopt);
% %Sbus_ac = makeSbus(ac_results.baseMVA, ac_results.bus, ac_results.gen);
% %P_in = real(Sbus_ac);
% obj_ac = ac_results.f;
% 
% %% Nonlinear ACOPF by Yimilp + ipopt
% % tic
% % mpc = ext2int(mpc);
% % Ori_res = fun_opf(mpc, mpopt);
% % obj1 = Ori_res.f;
% % Oriloss_base = get_losses(Ori_res.baseMVA, Ori_res.bus, Ori_res.branch);
% % Ploss_ori = real(Oriloss_base);
% % Qloss_ori = imag(Oriloss_base);
% % Pf_ori = Ori_res.branch(:,PF);
% % Pt_ori = Ori_res.branch(:,PT);
% % Qf_ori = Ori_res.branch(:,QF);
% % Qt_ori = Ori_res.branch(:,QT);
% % Oritotal_loss =  sum(Oriloss_base);
% % toc
% 
% %% Model-Driven Lossless Linear ACOPF by Yimilp + (gurobi/cplex)
% tic
% mpc = ext2int(mpc);
% MDLossless_res = Loss_Linear_opf(mpc, mpopt);
% obj5 = MDLossless_res.f;
% 
% %% Direct Model-Driven Lossy Linear ACOPF by Yimilp + (gurobi/cplex)
% tic
% mpc = ext2int(mpc);
% MDLossy_res = Lossy_Linear_opf(mpc, mpopt);
% obj6 = MDLossy_res.f;
% Ploss_lossy = MDLossy_res.Ploss;
% Qloss_lossy = MDLossy_res.Qloss;
% Pf_lossy = MDLossy_res.branch(:,PF);
% Pt_lossy = MDLossy_res.branch(:,PT);
% Qf_lossy = MDLossy_res.branch(:,QF);
% Qt_lossy = MDLossy_res.branch(:,QT);
% toc

%% Distflow by Yimilp + (ipopt)
tic
Dist_res = Distflow_opf(mpc, mpopt, Device_Info);
obj8 = Dist_res.obj;
toc
% 
%% SOCP Distflow by Yimilp + (ipopt/gurobi)
tic
SOCPDist_res = Distflow_SOCP_opf(mpc, mpopt, Device_Info);
obj9 = SOCPDist_res.obj;
toc

%% Model-Driven Lossless Linear Distflow by Yimilp + (gurobi/cplex)
tic
mpc = ext2int(mpc);
linDist_res = Distflow_linear_opf(mpc, mpopt, Device_Info);
obj10 = linDist_res.cost;
toc

disp('done');