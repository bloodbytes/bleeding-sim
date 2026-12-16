function vars = Module_RecordVariablesOverTime(...
    OvertimeVariables,...
    N, OneCycle, NextCycle, N_pulm, N_branch,  ...
    Left_Ventricle, Right_Ventricle, Left_Atrium, Right_Atrium, ...
    Vbnch, Vseg, Vvein, Vpulm, ...
    Pbnch, Pseg, Pvein, Ppulm, Ppulm_out, ...
    Qbnch_inp, Qbnch_out, Qseg, Qvein, Qpulm, ...
    Ra, La, Enor_cycle, tn, ...
    Pdia, P_systole, P_chamber, ...
    R_brnch_art, R_brnch_vein, R_pulm, R_systemic_vein, R_heart, ...
    Pprot_pl, Pprot_I, Plasma_compartment, Plasma_loss_rate, ...
    J_bleed, J_res, ...
    MCHC_over_time, Hb_level, Hb_gain_dt, Hb_loss, Hb_pool, ...
    Vpl, V_I, ISF_change3, ThirdSpacing_Vol, Plasma_dilution_percent_dt, ...
    Hct_dt, TBW, TBW_Osmoles, Osmolarity, ...
    RBCF, RBCF_loss, RBCF_Osmoles, RBCF_Osmolarity, ...
    NRBCF, NRBCF_Osmoles, NRBCF_Osmolarity, ...
    Plasma_Osmoles, Plasma_Osmolarity, Osmoles_difference, Osmoles_change, ...
    ECF, ECF_Osmoles, ECF_Osmolarity, ISF_P, ISF_Osmoles, ISF_Osmolarity, ...
    Plasma_Dextrose_Osmoles, Plasma_Dextrose_Osmoles_Metabolized, Total_blood_loss, Calculated_blood_volume, ...
    Fibrinogen_level, Fibrinogen_gain_dt, Fibrinogen_loss, Fibrinogen_pool, Fibrinogen_dilution_volume, ...
    Adjusted_platelet_count, Platelets_gain, Platelets_loss, Platelets_pool, Uncorrected_platelets_count, ...
    PT_dilution_curve_dt, INR, Colloid_compartment, ...
    NFR, J_lymph, ...
    RBC_transfusion_rate_dt, Plasma_transfusion_rate_dt, Platelet_transfusion_rate_dt, ...
    Crystalloid_infusion_rate_dt, CPD_rate_calculator_infused_dt, AS_rate_calculator_infused_dt, Total_inert_fluid_transfused, ...
    Fibrinogen_loss_CONSUMPTION_dt, BloodVolumeLossIteration_dt, ...
    PO2_consumption_avg, cap_press_VenousEnd, Qb, PO2_capdir_avg, Cap_O2_conc_avg)

% --------------------------------------------------------------
% RecordVariablesOverTime
% --------------------------------------------------------------
% Takes all over-time variables and writes the new values for the current
% cycle into their corresponding *_over_time arrays.
%
% INPUTS:
%   cycle      – current cycle index
%   N          – number of timesteps per cycle
%   OneCycle   – indices within one cycle (1:N)
%   NextCycle  – global indices ((cycle−1)*N+1 : cycle*N)
%   vars       – struct containing ALL simulation variables
%
% OUTPUT:
%   vars       – updated struct with all *_over_time arrays modified
% --------------------------------------------------------------


%% --- Heart Chambers ------------------------------------------------------
vars.VlV_over_time(NextCycle) = Left_Ventricle(1,OneCycle);
vars.PlV_over_time(NextCycle) = Left_Ventricle(2,OneCycle);
vars.QlV_over_time(NextCycle) = Left_Ventricle(3,OneCycle);

vars.VrV_over_time(NextCycle) = Right_Ventricle(1,OneCycle);
vars.PrV_over_time(NextCycle) = Right_Ventricle(2,OneCycle);
vars.QrV_over_time(NextCycle) = Right_Ventricle(3,OneCycle);

vars.VlA_over_time(NextCycle) = Left_Atrium(1,OneCycle);
vars.PlA_over_time(NextCycle) = Left_Atrium(2,OneCycle);
vars.QlA_over_time(NextCycle) = Left_Atrium(3,OneCycle);

vars.VrA_over_time(NextCycle) = Right_Atrium(1,OneCycle);
vars.PrA_over_time(NextCycle) = Right_Atrium(2,OneCycle);
vars.QrA_over_time(NextCycle) = Right_Atrium(3,OneCycle);

%% --- Branch, Segment, Vein, Pulmonary -----------------------------------
vars.Vbnch_over_time(:,NextCycle) = Vbnch(:,OneCycle);
vars.Vseg_over_time(:,NextCycle)  = Vseg(:,OneCycle);
vars.Vvein_over_time(NextCycle)   = Vvein(OneCycle);
vars.Vpulm_over_time(:,NextCycle) = Vpulm(:,OneCycle);

vars.Pbnch_over_time(:,NextCycle) = Pbnch(:,OneCycle);
vars.Pseg_over_time(:,NextCycle)  = Pseg(:,OneCycle);
vars.Pvein_over_time(NextCycle)   = Pvein(OneCycle);
vars.Ppulm_over_time(:,NextCycle) = Ppulm(:,OneCycle);

vars.Qbnch_inp_over_time(:,NextCycle)  = Qbnch_inp(:,OneCycle);
vars.Qbnch_out_over_time(:,NextCycle)  = Qbnch_out(:,OneCycle);
vars.Qseg_over_time(:,NextCycle)       = Qseg(:,OneCycle);
vars.Qvein_over_time(NextCycle)        = Qvein(OneCycle);
vars.Qpulm_over_time(:,NextCycle)      = Qpulm(:,OneCycle);

% Pulmonary pressure differences
for j = 2:N
    vars.Ppulm_diff(:,NextCycle(1)+j) = Ppulm(1:N_pulm,j) - Ppulm_out(1:N_pulm,j-1);
end

vars.Ra_over_time(NextCycle,:) = Ra(OneCycle,:);
vars.La_over_time(NextCycle,:) = La(OneCycle,:);

vars.R_brnch_art_over_time(NextCycle,1:N_branch) = R_brnch_art(OneCycle,:);
vars.R_brnch_vein_over_time(NextCycle,1:N_branch) = R_brnch_vein(OneCycle,:);
vars.R_pulm_over_time(NextCycle,1:N_pulm) = R_pulm(OneCycle,:);
vars.R_systemic_vein_over_time(NextCycle) = R_systemic_vein(OneCycle);
vars.R_heart_over_time(:,NextCycle) = R_heart(:,OneCycle);

% SystoleDiastole_over_time(NextCycle) = SystoleDiastole(OneCycle) ;
% Enor_cycle_avg(cycle,1:4) = sum(Enor_cycle(1:N,1:4))/N ;

vars.Enor_over_time(NextCycle,1:4) = Enor_cycle(OneCycle,1:4);
vars.tn_over_time(NextCycle,1:4)   = tn(OneCycle,1:4);
vars.Pdia_over_time(NextCycle,1:4) = Pdia(OneCycle,1:4);
vars.P_systole_over_time(NextCycle,1:4) = P_systole(OneCycle,1:4);
vars.P_chamber_over_time(NextCycle,1:4) = P_chamber(OneCycle,1:4);

%% --- Bleeding and Resuscitation ------------------------------------------
vars.J_bleed_over_time(NextCycle) = J_bleed(OneCycle);
vars.J_res_over_time(NextCycle)   = J_res(OneCycle);

% monitor Replacement formulas RBC, Plasma, & Platelet replacement
vars.RBC_transfusion_rate_over_time(NextCycle) = RBC_transfusion_rate_dt(OneCycle); 
vars.Plasma_transfusion_rate_over_time(NextCycle) = Plasma_transfusion_rate_dt(OneCycle); 
vars.Platelet_transfusion_rate_over_time(NextCycle) = Platelet_transfusion_rate_dt(OneCycle);

%% --- Infused Fluids -------------------------------------------------------
vars.Total_inert_fluid_transfused_over_time(NextCycle) = Total_inert_fluid_transfused(OneCycle);
vars.Crystalloid_infusion_rate_over_time(NextCycle) = Crystalloid_infusion_rate_dt(OneCycle);
vars.CPD_rate_calculator_infused_over_time(NextCycle) = CPD_rate_calculator_infused_dt(OneCycle);
vars.AS_rate_calculator_infused_over_time(NextCycle) = AS_rate_calculator_infused_dt(OneCycle);

%% --- Compartment Volumes --------------------------------------------------------
vars.ISF_P_over_time(NextCycle) = ISF_P(OneCycle);
vars.J_lymph_over_time(NextCycle) = J_lymph(OneCycle);
vars.NFR_over_time(NextCycle)  = NFR(OneCycle);

vars.Pprot_pl_over_time(NextCycle) = Pprot_pl(OneCycle); 
vars.Pprot_I_over_time(NextCycle)  = Pprot_I(OneCycle);
vars.V_I_over_time(NextCycle)      = V_I(OneCycle);

vars.Pseg1_over_time(NextCycle) = Pseg(1,OneCycle);

%% --- monitor Fluid balance parameters ------------------------------------------
% % ------------------------------------------------------
% %  ----------------------------
% % Hct, Plasma Volume (Vpl), Total body water (TBW), TBW_osmoles,
% % Red blood cell fluid compartment (RBCF), RBCF_osmoles, RBCF_osmolarity
% % Non-RBCF, NRBCF_osmoles, NRBCF_osmolarity, Plasma osmoles, plasma osmolarity
% % ECF, ECF_osmoles, ECF_osmolarity, 
% % ISF_P (ISF pressure), ISF_Osmoles, V_I (ISF volume), ISF_osmolarity
% % Plasma_Dextrose_Osmoles, Total_blood_loss, Calculated_blood_volume
% % INR, Fibrinogen, Adjusted platelet count
% % ------------------------------------------------------
% % ------------------------------------------------------

vars.Hct_over_time(NextCycle) = Hct_dt(OneCycle);
vars.MCHC_over_time(NextCycle) = MCHC_over_time(OneCycle);
vars.Vpl_over_time(NextCycle)  = Vpl(OneCycle);

vars.Hb_level_over_time(NextCycle) = Hb_level(OneCycle);
vars.Hb_gain_dt_over_time(NextCycle) = Hb_gain_dt(OneCycle);
vars.Hb_loss_over_time(NextCycle) = Hb_loss(OneCycle);
vars.Hb_pool_over_time(NextCycle) = Hb_pool(OneCycle);

vars.TBW_over_time(NextCycle) = TBW(OneCycle);
vars.TBW_Osmoles_over_time(NextCycle) = TBW_Osmoles(OneCycle);
vars.Osmolarity_over_time(NextCycle) = Osmolarity(OneCycle);

vars.RBCF_loss_over_time(NextCycle) = RBCF_loss(OneCycle);
vars.RBCF_over_time(NextCycle) = RBCF(OneCycle);
vars.RBCF_Osmoles_over_time(NextCycle) = RBCF_Osmoles(OneCycle);
vars.RBCF_Osmolarity_over_time(NextCycle) = RBCF_Osmolarity(OneCycle);

vars.NRBCF_over_time(NextCycle) = NRBCF(OneCycle);
vars.NRBCF_Osmoles_over_time(NextCycle) = NRBCF_Osmoles(OneCycle);
vars.NRBCF_Osmolarity_over_time(NextCycle) = NRBCF_Osmolarity(OneCycle);

vars.Plasma_Osmoles_over_time(NextCycle) = Plasma_Osmoles(OneCycle);
vars.Plasma_Osmolarity_over_time(NextCycle) = Plasma_Osmolarity(OneCycle);

vars.Osmoles_difference_over_time(NextCycle) = Osmoles_difference(OneCycle);
vars.Osmoles_change_over_time(NextCycle)     = Osmoles_change(OneCycle);

vars.ECF_over_time(NextCycle) = ECF(OneCycle);
vars.ECF_Osmoles_over_time(NextCycle) = ECF_Osmoles(OneCycle);
vars.ECF_Osmolarity_over_time(NextCycle) = ECF_Osmolarity(OneCycle);

vars.ISF_Osmoles_over_time(NextCycle) = ISF_Osmoles(OneCycle);
vars.ISF_Osmolarity_over_time(NextCycle) = ISF_Osmolarity(OneCycle);
vars.ISF_change3_over_time(NextCycle) = ISF_change3;

vars.Colloid_compartment_over_time(NextCycle) = Colloid_compartment(OneCycle);

vars.Plasma_dilution_percent_dt_over_time(NextCycle) = Plasma_dilution_percent_dt(OneCycle);
vars.PT_dilution_curve_dt_over_time(NextCycle) = PT_dilution_curve_dt(OneCycle);

vars.Fibrinogen_gain_dt_over_time(NextCycle) = Fibrinogen_gain_dt(OneCycle);
vars.Fibrinogen_loss_over_time(NextCycle) = Fibrinogen_loss(OneCycle);
vars.Fibrinogen_pool_over_time(NextCycle) = Fibrinogen_pool(OneCycle);
vars.Fibrinogen_dilution_volume_over_time(NextCycle) = Fibrinogen_dilution_volume(OneCycle);

vars.Platelets_gain_over_time(NextCycle) = Platelets_gain(OneCycle);
vars.Platelets_loss_over_time(NextCycle) = Platelets_loss(OneCycle);
vars.Platelets_pool_over_time(NextCycle) = Platelets_pool(OneCycle);

vars.Uncorrected_platelets_count_over_time(NextCycle) = Uncorrected_platelets_count(OneCycle);

vars.Plasma_Dextrose_Osmoles_Metabolized_over_time(NextCycle) = Plasma_Dextrose_Osmoles_Metabolized(OneCycle);
vars.Plasma_Dextrose_Osmoles_over_time(NextCycle) = Plasma_Dextrose_Osmoles(OneCycle);

vars.Total_blood_loss_over_time(NextCycle) = Total_blood_loss(OneCycle);
vars.Calculated_blood_volume_over_time(NextCycle) = Calculated_blood_volume(OneCycle);

vars.INR_over_time(NextCycle) = INR(OneCycle);
vars.Fibrinogen_level_over_time(NextCycle) = Fibrinogen_level(OneCycle);
vars.Adjusted_platelet_count_over_time(NextCycle) = Adjusted_platelet_count(OneCycle);

vars.Plasma_compartment_over_time(NextCycle) = Plasma_compartment(OneCycle);
vars.Plasma_loss_rate_over_time(NextCycle) = Plasma_loss_rate(OneCycle);

vars.ThirdSpacing_Vol_over_time(NextCycle) = ThirdSpacing_Vol(OneCycle);

vars.Fibrinogen_loss_CONSUMPTION_over_time(NextCycle) = Fibrinogen_loss_CONSUMPTION_dt(OneCycle);
vars.BloodVolumeLossIteration_over_time(NextCycle) = BloodVolumeLossIteration_dt(OneCycle);
% % ------------------------------------------------------
% % End of monitor Fluid balance parameters ----------------------------
% % ------------------------------------------------------
% 

%% --- Tissue Oxygenation ---------------------------------------------------
vars.PO2_consumption_over_time(NextCycle) = PO2_consumption_avg(OneCycle);
vars.P_EC_over_time(NextCycle)           = cap_press_VenousEnd(OneCycle);
vars.Qb_over_time(NextCycle)             = Qb(OneCycle);
vars.PO2_capdir_over_time(NextCycle)     = PO2_capdir_avg(OneCycle);
vars.C_avg_over_time(NextCycle)          = Cap_O2_conc_avg(OneCycle);

end
