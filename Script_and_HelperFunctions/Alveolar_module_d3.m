function O2module = Alveolar_module_d3( ...
    Km, M_elem, ...
    Qb, c_seg_vol, ...
    r_capillary, Cijt_tissue_capacitance, ...
    alpha_c, O2_Hb, Adair_table, SaO2_pred, ...
    K_t_tot_dt, ...
    Hct_dt, MCHC, ...
    PO2, cap_press, Cap_O2_conc, ...
    g_d_u, Y_Cdt, multip, ...
    t_elem, capillary_segments,...
    t,secperbeat,cycle)

% Variables being passed for:
% Km, M_elem, ... % consumption
% Qb, c_seg_vol, ... % capillary o2 concentration
% r_capillary, ... 
% K_t_tot, % will calculate every iteration dt
% Hct, MCHC, % will calculate every iteration dt

% Goal will be to save the pO2, O2 consumption, O2 concentration, and
% capillary O2 pressure


% ---------------------------------------------------------------
% ---------------------------------------------------------------
% ------ Run the Tissue Oxygenation module ------------
% ---------------------------------------------------------------
% ---------------------------------------------------------------


% ----------------------------------------------------------------------------------
% -------- Step 1: Redefine tissue geometric values if capillary radius changes -----
% ----------------------------------------------------------------------------------

% CV:
% We may ultimately decide to keep capillary radius constant -> for now
% removed re-defining this seciton

% -------------------------------------------------------
% ------ Step 2: Run the consumption_hct.m module -------
% -------------------------------------------------------

% Calculate the Oxygen Consumption 
part_one = (Km + PO2(1:t_elem,t-1)) ;
part_two = PO2(1:t_elem,t-1)./ part_one ;
part_three = 1*M_elem(1:t_elem)' .* part_two ; % With M0
compare = max(part_three, 0) ;
PO2_consmp(1:t_elem,t) = compare;
% PO2_consmp(40:50,t) = 10*PO2_consmp(40:50,t);

% Calculate the flow of new blood into the next capillary segment
O2_conc_CapFlow_perUnitVol = Qb(cycle)*secperbeat*(1/1000)/c_seg_vol; % concentration in a ?branch?
Fraction_CapO2Conc_withNewVol = 1/(1+O2_conc_CapFlow_perUnitVol); 
c_conct_v=O2_conc_CapFlow_perUnitVol*Fraction_CapO2Conc_withNewVol;

% HCT deleted, SEE DERIVATION on NOTES FROM 20231215_slides
% CV: note to self 12/28 -> double check derivation -> original had
% c_cont_f????
Cap_O2_conct_pres = (2/r_capillary(cycle))*secperbeat*(1/1000)*K_t_tot_dt(t); 

% Cap_O2_conc(1,t) = alpha_c * PO2_avg_plot(cycle-1) + Hct(cycle-1)*(MCHC(cycle-1)/100)*O2_Hb * Adair_table(round(PO2_avg_plot(cycle-1))) ;
% Cap_O2_conc(1,t) = alpha_c * CapPress_Avg_cycle(cycle-1) + Hct(cycle-1)*(MCHC(cycle-1)/100)*O2_Hb * Adair_table(round(CapPress_Avg_cycle(cycle-1))) ;
% Cap_O2_conc(1,t) = alpha_c * cap_press(1,t-1) + Hct(cycle-1)*(MCHC(cycle-1)/100)*O2_Hb * Adair_table(round(cap_press(1,t-1))) ;
Cap_O2_conc(1,t) = alpha_c * cap_press(1,1) + Hct_dt(t)*(MCHC(cycle-1)/100)*O2_Hb * Adair_table(round(cap_press(1,1))) ;

for x=1:capillary_segments
        % --- using PO2 ------
        % SaO2(x,t) = (Cap_O2_conc(x,t) - alpha_c * PO2_avg_plot(cycle-1)) / (Hct(cycle-1)*(MCHC(cycle-1)/100) * O2_Hb) ; %hemoglobin oxygen saturation curve
        % --- using PO2 ------
        SaO2(x,t) = (Cap_O2_conc(x,t) - alpha_c * cap_press(1,1)) / (Hct_dt(t)*(MCHC(cycle-1)/100) * O2_Hb) ; %hemoglobin oxygen saturation curve
        cap_press(x,t) = fzero(@(pO2) SaO2_pred(pO2)-SaO2(x,t), rand);
end

% PO2_consmp(30:40,t) = 100*0.4e-12;
% PO2_consmp(40:50,t) = 200*0.4e-12;
% PO2_consmp(40:50,t) = 1000*0.4e-12;
% cap_press(40:50,t) = 70;

Cap_O2_conct_gradient(1,t) = 0 ;
Cap_O2_conct_gradient(2:capillary_segments,t) = cap_press(2:capillary_segments,t) - PO2(2:capillary_segments,t-1) ;
% plot(2:capillary_segments,Cap_O2_conct_gradient(2:capillary_segments,t))
% plot(2:capillary_segments,Cap_O2_conct_gradient(2:capillary_segments,1:N))

% Update Cap_O2_conc for all segments at once

Flow_Towards_AxialUnit(1,t) = 0; % Flow towards capillary segment 1 = 0 ("assume" equal to arterial O2 concentration)
Flow_Towards_AxialUnit(2:capillary_segments,t) = Cap_O2_conc(1:capillary_segments-1, t-1); % Flow towards capillary segment 2:49 = concentration from 1:48
% Flow_Towards_AxialUnit(2:capillary_segments-1,t) = Cap_O2_conc(1:capillary_segments-2, t-1); % Flow towards capillary segment 2:49 = concentration from 1:48
% Flow_Towards_AxialUnit(capillary_segments,t) = Cap_O2_conc(capillary_segments-1, t-1); % Flow towards capillary segment 50 = Concentration from 49

Flow_Away_AxialUnit(1:capillary_segments,t) = Cap_O2_conc(1:capillary_segments, t-1); % flow away for segment 1:50 = 1:50 @ t-1
% Flow_Away_AxialUnit(1:capillary_segments,t) = Cap_O2_conc(1:capillary_segments, t-1); % flow away for segment 1:49 = 1:49 @ t-1
% Flow_Away_AxialUnit(capillary_segments,t) = Cap_O2_conc(capillary_segments, t-1) - Venous_cap_O2_gradient; % flow away for segment 1:50 = 1:50 @ t-1

Net_flow_AxialUnit(1:capillary_segments,t) = Flow_Towards_AxialUnit(1:capillary_segments,t) - Flow_Away_AxialUnit(1:capillary_segments,t) ;


Cap_O2_conc(2:capillary_segments, t+1) = Cap_O2_conc(2:capillary_segments, t) ...
    + 2*O2_conc_CapFlow_perUnitVol * (Net_flow_AxialUnit(2:capillary_segments,t)) ...
    - Cap_O2_conct_pres * Cap_O2_conct_gradient(2:capillary_segments,t);


% ---------------------------------------------
% ---------------------------------------------
% Use the Output (Y_Cdt) of the AdmittanceMatrix module
% ---------------------------------------------
% ---------------------------------------------


inv_t_cap = (1./Cijt_tissue_capacitance') ;
inv_t_cap_dt = inv_t_cap * secperbeat*(1/1000) ;
multip(1:capillary_segments) = g_d_u(1)' .* cap_press(:,t) ;

PO2(1:t_elem,t) =  PO2(1:t_elem,t-1) - Y_Cdt(1:t_elem,1:t_elem,t)*PO2(1:t_elem,t-1) - PO2_consmp(:,t).*inv_t_cap_dt + multip'.*inv_t_cap_dt ; 
% PO2(1:t_elem,t) =  PO2(1:t_elem,t-1) - Y_Cdt(1:t_elem,1:t_elem,t-1)*PO2(1:t_elem,t-1) - PO2_consmp(:,t).*inv_t_cap_dt + multip.*inv_t_cap_dt ; 

O2module.PO2 = PO2(1:t_elem,t);
O2module.Cap_O2_conc = Cap_O2_conc(1:capillary_segments, t+1);
O2module.PO2_consmp = PO2_consmp(1:t_elem,t);
O2module.cap_press = cap_press(1:capillary_segments, t);


end % END OF FUNCTION
