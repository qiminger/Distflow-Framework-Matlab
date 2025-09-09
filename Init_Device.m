function [Device_Info] = Init_Device(Type,Variable)
%% Objective Options
switch Type
    case 1 %最小调整量
        Device_Info.Objective='Min Adjustment';
    case 2 % 网损最小
        Device_Info.Objective='Min Loss';
    case 3% 混合12
        Device_Info.Objective='Hybrid';
    case 4 %最小电压偏差率
        Device_Info.Objective='Min_Voltage_deviation_rate';
    case 5 % 混合14
        Device_Info.Objective='Min_VDR_and_Min_Adj';
    case 6 %DG消纳
        Device_Info.Objective='DG_Consumption';
    case 7
        Device_Info.Objective= 'Pg_min';
end

switch Variable
    case 1
        Device_Info.Opt_Variable = 'Active_Power';
    case 2
        Device_Info.Opt_Variable = 'Reactive_Power';
end