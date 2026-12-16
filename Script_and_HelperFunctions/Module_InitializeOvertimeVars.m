function OvertimeVariables = Module_InitializeOvertimeVars(N, duration, N_branch, N_seg, N_pulm, ...
    Left_Ventricle, Right_Ventricle, Left_Atrium, Right_Atrium, ...
    Cpl_body, C_I_body, Pprot_pl, Pprot_I, Plasma_compartment, Plasma_loss_rate, ...
    Hb_level, Hb_gain, Hb_loss, Hb_pool, ...
    Vpl, V_I, Plasma_dilution_percent_dt, ...
    Hct, TBW, TBW_Osmoles, Osmolarity, ...
    RBCF, RBCF_loss, RBCF_Osmoles, RBCF_Osmolarity, ...
    NRBCF, NRBCF_Osmoles, NRBCF_Osmolarity, ...
    Plasma_Osmoles, Plasma_Osmolarity, Osmoles_difference, Osmoles_change, ...
    ECF, ECF_Osmoles, ECF_Osmolarity, ISF_P, ISF_Osmoles, ISF_Osmolarity, ...
    Plasma_Dextrose_Osmoles, Plasma_Dextrose_Osmoles_Metabolized, Total_blood_loss, Calculated_blood_volume, ...
    Fibrinogen_level, Fibrinogen_gain_dt, Fibrinogen_loss, Fibrinogen_pool, Fibrinogen_dilution_volume, ...
    Adjusted_platelet_count, Platelets_gain, Platelets_loss, Platelets_pool, Uncorrected_platelets_count, ...
    PT_dilution_curve_dt, INR, Colloid_compartment, ...
    CapillaryDiameter_um, viscfacrel45, Cvar, viscfactrel, relative_apparent_viscosity, ...
    NFR, J_lymph, ...
    Pseg, R_brnch_art, R_pulm, R_systemic_vein, ...
    RBC_transfusion_rate, Plasma_transfusion_rate, Platelet_transfusion_rate);


N_dur = N*duration;

% Preallocate everything int to a struct
OvertimeVariables = struct();

% One cycle index
OvertimeVariables.OneCycle = 1:N;

% % monitor Phase of Systole/Diastole Overtime
OvertimeVariables.SystoleDiastole_over_time = zeros(1, N_dur);

% =============================
%      Vessel compartment volumes/Pressure/Flows
% =============================
OvertimeVariables.Vbnch_over_time = zeros(N_branch, N_dur);
OvertimeVariables.Vseg_over_time  = zeros(N_seg,    N_dur);
OvertimeVariables.Vvein_over_time = zeros(1,               N_dur);
OvertimeVariables.Vpulm_over_time = zeros(N_pulm,   N_dur);

OvertimeVariables.Pbnch_over_time = zeros(N_branch, N_dur);
OvertimeVariables.Pseg_over_time  = zeros(N_seg,    N_dur);
OvertimeVariables.Pvein_over_time = zeros(1,               N_dur);
OvertimeVariables.Ppulm_over_time = zeros(N_pulm,   N_dur);

OvertimeVariables.Qbnch_inp_over_time = zeros(N_branch, N_dur);
OvertimeVariables.Qbnch_out_over_time = zeros(N_branch, N_dur);
OvertimeVariables.Qseg_over_time  = zeros(N_seg,    N_dur);
OvertimeVariables.Qvein_over_time = zeros(1,               N_dur);
OvertimeVariables.Qpulm_over_time = zeros(N_pulm,   N_dur);

OvertimeVariables.Pseg1_over_time = zeros(1,               N_dur);
OvertimeVariables.Pseg1_over_time(1) = Pseg(1,1);

OvertimeVariables.Ra_over_time  = zeros(N_dur, N_seg);
OvertimeVariables.La_over_time  = zeros(N_dur, N_seg);

% =============================
%      Heart chambers
% =============================

% Left Ventricle
OvertimeVariables.VlV_over_time = zeros(1, N_dur);
OvertimeVariables.PlV_over_time = zeros(1, N_dur);
OvertimeVariables.QlV_over_time = zeros(1, N_dur);

OvertimeVariables.VlV_over_time(1) = Left_Ventricle(1,1);
OvertimeVariables.PlV_over_time(1) = Left_Ventricle(2,1);
OvertimeVariables.QlV_over_time(1) = Left_Ventricle(3,1);

% Right Ventricle
OvertimeVariables.VrV_over_time = zeros(1, N_dur);
OvertimeVariables.PrV_over_time = zeros(1, N_dur);
OvertimeVariables.QrV_over_time = zeros(1, N_dur);

OvertimeVariables.VrV_over_time(1) = Right_Ventricle(1,1);
OvertimeVariables.PrV_over_time(1) = Right_Ventricle(2,1);
OvertimeVariables.QrV_over_time(1) = Right_Ventricle(3,1);

% Left Atrium
OvertimeVariables.VlA_over_time = zeros(1, N_dur);
OvertimeVariables.PlA_over_time = zeros(1, N_dur);
OvertimeVariables.QlA_over_time = zeros(1, N_dur);

OvertimeVariables.VlA_over_time(1) = Left_Atrium(1,1);
OvertimeVariables.PlA_over_time(1) = Left_Atrium(2,1);
OvertimeVariables.QlA_over_time(1) = Left_Atrium(3,1);

% Right Atrium
OvertimeVariables.VrA_over_time = zeros(1, N_dur);
OvertimeVariables.PrA_over_time = zeros(1, N_dur);
OvertimeVariables.QrA_over_time = zeros(1, N_dur);

OvertimeVariables.VrA_over_time(1) = Right_Atrium(1,1);
OvertimeVariables.PrA_over_time(1) = Right_Atrium(2,1);
OvertimeVariables.QrA_over_time(1) = Right_Atrium(3,1);

% =============================
%   Bleeding Rate
% =============================
OvertimeVariables.J_bleed_over_time = zeros(N_dur,1);
OvertimeVariables.J_res_over_time   = zeros(N_dur,1);

% =============================
%   Replacement Formulas
% =============================
OvertimeVariables.RBC_transfusion_rate_over_time = zeros(N_dur,1);
OvertimeVariables.Plasma_transfusion_rate_over_time = zeros(N_dur,1);
OvertimeVariables.Platelet_transfusion_rate_over_time = zeros(N_dur,1);

OvertimeVariables.RBC_transfusion_rate_over_time(1) = RBC_transfusion_rate(1);
OvertimeVariables.Plasma_transfusion_rate_over_time(1) = Plasma_transfusion_rate(1);
OvertimeVariables.Platelet_transfusion_rate_over_time(1) = Platelet_transfusion_rate(1);

% =============================
%   Transfused fluids
% =============================
OvertimeVariables.Total_inert_fluid_transfused_over_time = zeros(N_dur,1);
OvertimeVariables.Crystalloid_infusion_rate_over_time = zeros(N_dur,1);
OvertimeVariables.CPD_rate_calculator_infused_over_time = zeros(N_dur,1);
OvertimeVariables.AS_rate_calculator_infused_over_time = zeros(N_dur,1);

% =============================
%   Protein Concentrations / Plasma Compartment
% =============================

OvertimeVariables.Cpl_over_time = zeros(N_dur,1);          
OvertimeVariables.C_I_over_time = zeros(N_dur,1);          
OvertimeVariables.Pprot_pl_over_time = zeros(N_dur,1);     
OvertimeVariables.Pprot_I_over_time = zeros(N_dur,1);  
OvertimeVariables.Plasma_compartment_over_time = zeros(N_dur,1);
OvertimeVariables.Plasma_loss_rate_over_time = zeros(N_dur,1);
OvertimeVariables.Weight_prot_bld_over_time = zeros(N_dur,1);

OvertimeVariables.Cpl_over_time(1) = Cpl_body(1);
OvertimeVariables.C_I_over_time(1) = C_I_body(1);
OvertimeVariables.Pprot_pl_over_time(1) = Pprot_pl(1);
OvertimeVariables.Pprot_I_over_time(1) = Pprot_I(1);
OvertimeVariables.Plasma_compartment_over_time(1) = Plasma_compartment(1);
OvertimeVariables.Plasma_loss_rate_over_time(1) = Plasma_loss_rate(1);
OvertimeVariables.Weight_prot_bld_over_time(1) = Cpl_body(1)*Vpl(1);

% =============================
%   Hemoglobin
% =============================

OvertimeVariables.Hb_level_over_time = zeros(N_dur,1);          
OvertimeVariables.Hb_gain_dt_over_time = zeros(N_dur,1);       
OvertimeVariables.Hb_loss_over_time = zeros(N_dur,1);           
OvertimeVariables.Hb_pool_over_time = zeros(N_dur,1);  

OvertimeVariables.Hb_level_over_time(1) = Hb_level(1);
OvertimeVariables.Hb_gain_dt_over_time(1) = Hb_gain(1);
OvertimeVariables.Hb_loss_over_time(1) = Hb_loss(1);
OvertimeVariables.Hb_pool_over_time(1) = Hb_pool(1);

% =============================
%   Starling and ISF
% =============================

OvertimeVariables.NFR_over_time = zeros(N_dur,1);
OvertimeVariables.J_lymph_over_time = zeros(N_dur,1);

OvertimeVariables.NFR_over_time(1) = NFR(1);
OvertimeVariables.J_lymph_over_time(1) = J_lymph(1);

% =============================
% % monitor Fluid balance parameters
% % Hct, Plasma Volume (Vpl), Total body water (TBW), TBW_osmoles,
% % Red blood cell fluid compartment (RBCF), RBCF_osmoles, RBCF_osmolarity
% % Non-RBCF, NRBCF_osmoles, NRBCF_osmolarity, Plasma osmoles, plasma osmolarity
% % ECF, ECF_osmoles, ECF_osmolarity, 
% % ISF_P (ISF pressure), ISF_Osmoles, V_I (ISF volume), ISF_osmolarity
% % Plasma_DeN_durtrose_Osmoles, Total_blood_loss, Calculated_blood_volume
% % INR, Fibrinogen, Adjusted platelet count
% =============================

OvertimeVariables.Hct_over_time = zeros(N_dur,1);
OvertimeVariables.Vpl_over_time = zeros(N_dur,1);
OvertimeVariables.V_I_over_time = zeros(N_dur,1);
OvertimeVariables.TBW_over_time = zeros(N_dur,1);
OvertimeVariables.TBW_Osmoles_over_time = zeros(N_dur,1);
OvertimeVariables.Osmolarity_over_time = zeros(N_dur,1);
OvertimeVariables.RBCF_loss_over_time = zeros(N_dur,1);
OvertimeVariables.RBCF_over_time = zeros(N_dur,1);
OvertimeVariables.RBCF_Osmoles_over_time = zeros(N_dur,1);
OvertimeVariables.RBCF_Osmolarity_over_time = zeros(N_dur,1);
OvertimeVariables.NRBCF_over_time = zeros(N_dur,1);
OvertimeVariables.NRBCF_Osmoles_over_time = zeros(N_dur,1);
OvertimeVariables.NRBCF_Osmolarity_over_time = zeros(N_dur,1);
OvertimeVariables.Plasma_Osmoles_over_time = zeros(N_dur,1);
OvertimeVariables.Plasma_Osmolarity_over_time = zeros(N_dur,1);
OvertimeVariables.Osmoles_difference_over_time = zeros(N_dur,1);
OvertimeVariables.Osmoles_change_over_time = zeros(N_dur,1);

OvertimeVariables.Hct_over_time(1) = Hct(1);
OvertimeVariables.Vpl_over_time(1) = Vpl(1);
OvertimeVariables.V_I_over_time(1) = V_I(1);
OvertimeVariables.TBW_over_time(1) = TBW(1);
OvertimeVariables.TBW_Osmoles_over_time(1) = TBW_Osmoles(1);
OvertimeVariables.Osmolarity_over_time(1) = Osmolarity(1);
OvertimeVariables.RBCF_loss_over_time(1) = RBCF_loss(1);
OvertimeVariables.RBCF_over_time(1) = RBCF(1);
OvertimeVariables.RBCF_Osmoles_over_time(1) = RBCF_Osmoles(1);
OvertimeVariables.RBCF_Osmolarity_over_time(1) = RBCF_Osmolarity(1);
OvertimeVariables.NRBCF_over_time(1) = NRBCF(1);
OvertimeVariables.NRBCF_Osmoles_over_time(1) = NRBCF_Osmoles(1);
OvertimeVariables.NRBCF_Osmolarity_over_time(1) = NRBCF_Osmolarity(1);
OvertimeVariables.Plasma_Osmoles_over_time(1) = Plasma_Osmoles(1);
OvertimeVariables.Plasma_Osmolarity_over_time(1) = Plasma_Osmolarity(1);
OvertimeVariables.Osmoles_difference_over_time(1) = Osmoles_difference(1);
OvertimeVariables.Osmoles_change_over_time(1) = Osmoles_change(1);


% =============================
%   ECF and ISF
% =============================

OvertimeVariables.ECF_over_time = zeros(N_dur,1);
OvertimeVariables.ECF_Osmoles_over_time = zeros(N_dur,1);
OvertimeVariables.ECF_Osmolarity_over_time = zeros(N_dur,1);
OvertimeVariables.ISF_P_over_time = zeros(N_dur,1);
OvertimeVariables.ISF_Osmoles_over_time = zeros(N_dur,1);
OvertimeVariables.ISF_over_time = zeros(N_dur,1);
OvertimeVariables.ISF_Osmolarity_over_time = zeros(N_dur,1);
OvertimeVariables.ISF_change3_over_time = zeros(N_dur,1);

OvertimeVariables.ECF_over_time(1) = ECF(1);
OvertimeVariables.ECF_Osmoles_over_time(1) = ECF_Osmoles(1);
OvertimeVariables.ECF_Osmolarity_over_time(1) = ECF_Osmolarity(1);
OvertimeVariables.ISF_P_over_time(1) = ISF_P(1);
OvertimeVariables.ISF_Osmoles_over_time(1) = ISF_Osmoles(1);
OvertimeVariables.ISF_over_time(1) = V_I(1);
OvertimeVariables.ISF_Osmolarity_over_time(1) = ISF_Osmolarity(1);

% =============================
%   DeN_durtrose & blood volume
% =============================

OvertimeVariables.Plasma_Dextrose_Osmoles_Metabolized_over_time = zeros(N_dur,1);
OvertimeVariables.Plasma_Dextrose_Osmoles_over_time = zeros(N_dur,1);
OvertimeVariables.Total_blood_loss_over_time = zeros(N_dur,1);
OvertimeVariables.Calculated_blood_volume_over_time = zeros(N_dur,1);

OvertimeVariables.Plasma_Dextrose_Osmoles_Metabolized_over_time(1) = Plasma_Dextrose_Osmoles_Metabolized(1);
OvertimeVariables.Plasma_Dextrose_Osmoles_over_time(1) = Plasma_Dextrose_Osmoles(1);
OvertimeVariables.Total_blood_loss_over_time(1) = Total_blood_loss(1);
OvertimeVariables.Calculated_blood_volume_over_time(1) = Calculated_blood_volume(1);

% =============================
%   Coagulation
% =============================

OvertimeVariables.Fibrinogen_gain_dt = zeros(N,1);
OvertimeVariables.PT_dilution_curve_over_time = zeros(N_dur,1);
OvertimeVariables.INR_over_time = zeros(N_dur,1);
OvertimeVariables.Fibrinogen_level_over_time = zeros(N_dur,1);
OvertimeVariables.Adjusted_platelet_count_over_time = zeros(N_dur,1);
OvertimeVariables.Colloid_compartment_over_time = zeros(N_dur,1);
OvertimeVariables.Plasma_dilution_percent_dt_over_time = zeros(N_dur,1);
OvertimeVariables.PT_dilution_curve_dt_over_time = zeros(N_dur,1);
OvertimeVariables.Fibrinogen_gain_dt_over_time = zeros(N_dur,1);
OvertimeVariables.Fibrinogen_loss_over_time = zeros(N_dur,1);
OvertimeVariables.Fibrinogen_pool_over_time = zeros(N_dur,1);
OvertimeVariables.Fibrinogen_dilution_volume_over_time = zeros(N_dur,1);
OvertimeVariables.Platelets_gain_over_time = zeros(N_dur,1);
OvertimeVariables.Platelets_loss_over_time = zeros(N_dur,1);
OvertimeVariables.Platelets_pool_over_time = zeros(N_dur,1);
OvertimeVariables.Uncorrected_platelets_count_over_time = zeros(N_dur,1);

OvertimeVariables.PT_dilution_curve_over_time(1) = PT_dilution_curve_dt(1);
OvertimeVariables.INR_over_time(1) = INR(1);
OvertimeVariables.Fibrinogen_level_over_time(1) = Fibrinogen_level(1);
OvertimeVariables.Adjusted_platelet_count_over_time(1) = Adjusted_platelet_count(1);
OvertimeVariables.Colloid_compartment_over_time(1) = Colloid_compartment(1);
OvertimeVariables.Plasma_dilution_percent_dt_over_time(1) = Plasma_dilution_percent_dt(1);
OvertimeVariables.Fibrinogen_gain_dt_over_time(1) = Fibrinogen_gain_dt(1);
OvertimeVariables.Fibrinogen_loss_over_time(1) = Fibrinogen_loss(1);
OvertimeVariables.Fibrinogen_pool_over_time(1) = Fibrinogen_pool(1);
OvertimeVariables.Fibrinogen_dilution_volume_over_time(1) = Fibrinogen_dilution_volume(1);
OvertimeVariables.Platelets_gain_over_time(1) = Platelets_gain(1);
OvertimeVariables.Platelets_loss_over_time(1) = Platelets_loss(1);
OvertimeVariables.Platelets_pool_over_time(1) = Platelets_pool(1);
OvertimeVariables.Uncorrected_platelets_count_over_time(1) = Uncorrected_platelets_count(1);

% =============================
%   Oxygenation
% =============================

OvertimeVariables.avg_tissue_PO2_over_time = zeros(N_dur,1);
OvertimeVariables.PO2_consumption_over_time = zeros(N_dur,1);
OvertimeVariables.P_EC_over_time = zeros(N_dur,1);
OvertimeVariables.Qb_over_time = zeros(N_dur,1);
OvertimeVariables.PO2_capdir_over_time = zeros(N_dur,1);
OvertimeVariables.C_avg_over_time = zeros(N_dur,1);


% =============================
%   Resistances
% =============================

OvertimeVariables.Pdia_over_time = zeros(N_dur,4);
OvertimeVariables.Enor_over_time = zeros(N_dur,4);

OvertimeVariables.R_brnch_art_over_time = zeros(duration, N_branch);
OvertimeVariables.R_brnch_art_over_time(1,:) = R_brnch_art(1,:);

OvertimeVariables.R_brnch_vein_over_time = zeros(duration, N_branch);
OvertimeVariables.R_brnch_vein_over_time(1,:) = R_brnch_art(1,:);

OvertimeVariables.R_pulm_over_time = zeros(duration, N_pulm);
OvertimeVariables.R_pulm_over_time(1,:) = R_pulm(1,:);

OvertimeVariables.R_systemic_vein_over_time = zeros(duration,1);
OvertimeVariables.R_systemic_vein_over_time(1) = R_systemic_vein(1);

OvertimeVariables.R_heart_over_time = zeros(4, N_dur);

% =============================
%   Misc vascular
% =============================

OvertimeVariables.CapillaryDiameter_over_time = zeros(duration,1);
OvertimeVariables.viscfacrel45_over_time = zeros(duration,1);
OvertimeVariables.Cvar_over_time = zeros(duration,1);
OvertimeVariables.viscfactrel_over_time = zeros(duration,1);
OvertimeVariables.relative_apparent_viscosity_over_time = zeros(duration,1);

OvertimeVariables.CapillaryDiameter_over_time(1) = CapillaryDiameter_um;
OvertimeVariables.viscfacrel45_over_time(1) = viscfacrel45;
OvertimeVariables.Cvar_over_time(1) = Cvar;
OvertimeVariables.viscfactrel_over_time(1) = viscfactrel;
OvertimeVariables.relative_apparent_viscosity_over_time(1) = relative_apparent_viscosity;

OvertimeVariables.ThirdSpacing_Vol_over_time = zeros(N_dur,1);
OvertimeVariables.Fibrinogen_loss_CONSUMPTION_over_time = zeros(N_dur,1);
OvertimeVariables.BloodVolumeLossIteration_over_time = zeros(N_dur,1);

% =============================
% Return the state struct
% =============================
end
