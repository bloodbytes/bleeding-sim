function prod = PAMPer_d3( ...
        equilibrationC, ...
        phaseOne, phaseTwo, phaseThree, phaseFour, ...
        phaseFourB, phaseFive, phaseSix, Minute, ...
        SBP, HR, tissue_lactate, shockindex, ...
        Age, ...
        ControlVsPlasma, ...
        InterfacilityTransport_giveRBC, Total_Crystalloid_Infused, ...
        RBCPlasma_Prehosp_flowspeed, Crystalloid_flowspeed, ...
        ED_flowspeed, TimeToChangeBag, ...
        mlper_rbc, crystalloid_bag_volume, ...
        RBC_inclusion, PAMPer_Criteria, ScenePatients_giveRBCvsCrystalloid, ...
        active_Crystalloid_infusion, active_RBC_transfusion, active_Plasma_transfusion, ...
        end_crystalloid_infusion, end_RBC_infusion, end_plasma_infusion, ...
        give_crystalloid, pulse_blood_expanded, ...
        tmp_rbc, tmp_plasma, tmp_plt, tmp_wb, ...
        give_rbc, give_plasma, give_platelet, give_wb, ...
        rbcprodnum, plasprodnum, pltprodnum, wbprodnum, ...
        RBCmatrix, Plasmamatrix, Plateletmatrix, WBmatrix, ...
        cycle, duration, sectomin ...
    )

% sectomin=1;

rbc_pulse = [ones(1,RBCPlasma_Prehosp_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin)] ;
plasma_pulse = [ones(1,RBCPlasma_Prehosp_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin)] ;
% TimePerBag = RBCPlasma_Prehosp_flowspeed*sectomin + TimeToChangeBag*sectomin;
TimePerBag = length(rbc_pulse);

rbc_ED_pulse = [ones(1,ED_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin)] ;

control_arm_IQR_xtal_max = 1500;
Intervention_arm_IQR_xtal_max = 1250;

% Assuming 50 ml/min and we are doing 500 ml bolus
% RBCPlasma_Prehosp_flowspeed == 3-5 min per bag == High volume/Rapid infuser
% Crystalloid_flowspeed == 10 min per bag == Keep vein open "KVO" speed
CrystalloidBolus = [ones(1,RBCPlasma_Prehosp_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin)] ;
% CrystalloidBolus = [ones(1,Crystalloid_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin)] ;

TimePerCrystalloid = length(CrystalloidBolus);

% -----------------------------------------------
% -----------------------------------------------
% -------------- Control Arm --------------------
% -----------------------------------------------
% -----------------------------------------------

if ControlVsPlasma == 0

    % ---------------------------------
    % Start of give_RBC -------------------------------
    % ---------------------------------
    
    % Protocol for Air Medical Red Blood Cell Transfusion - Table S3 (PAMPer)
    %RBC transfusion should be administered after 1L of crystalloid total has been received by an 
    %injured patient and any one of the following are present:
    %1. Hypotension with systolic blood pressure <90mmHg
    %2. Changes in mental status
    %3. Changes in skin color (pallor, mottling or cyanosis)
    %4. Tachycardia with heart rate >120 beats per minute
    %5. Capillary refill >2 seconds
    %6. Urine output <30 ml/hour for ≥4 hours (inter-facility transports)
    %7. tissue_lactate level ≥4 mmol/L
    %8. Shock index (HR/SBP) >0.9
    %9. RBC transfusion initiated at a referring facility (inter-facility transports)
    %In cases of penetrating wounds or clinical evidence of active bleeding, RBC may be initiated 
    %earlier through consultation with a medical command physician.
    
    RBC_inclusion(cycle) = (SBP(cycle)<90 || HR(cycle) > 120 || tissue_lactate(cycle) >= 4 || shockindex(cycle) > 0.9 ) || (InterfacilityTransport_giveRBC == 1) ;
    
    %  ------------------------------------------------
    % First check if actively giving crystalloid fluids
    %  ------------------------------------------------
    % if (give_crystalloid(cycle) == 1 && cycle <= end_crystalloid_infusion)
    active_Crystalloid_infusion = 0;
    if (give_crystalloid(cycle) == 1) || (cycle > (phaseTwo+sectomin) && cycle <= end_crystalloid_infusion)
        active_Crystalloid_infusion = 1;
    end

    %  ------------------------------------------------
    %  check if actively giving RBC
    %  ------------------------------------------------
    % if pulse_blood_expanded(cycle,1) == 1 || pulse_blood_expanded(cycle-2*sectomin, 1) == 0 && cycle <= end_RBC_infusion % account for time to change the bag
    % if (pulse_blood_expanded(cycle,1) == 1 && cycle <= end_RBC_infusion) % account for time to change the bag
    active_RBC_transfusion = 0;
    if (pulse_blood_expanded(cycle,1) == 1) || (cycle > phaseTwo + sectomin && cycle <= end_RBC_infusion) % account for time to change the bag
        active_RBC_transfusion = 1;  % placeholder to indicate that a transfusion is given
    end

    %  ------------------------------------------------
    % Now: if not active transfusion & 1L bolus already given switch to PAMPER GDT therapy
    % 
    % 1. If we meet inclusion + RBC available (scenepatients variable) -> give RBC
    % 2. If we meet inclusion + RBC unavailable -> give 500 ml crystalloid bolus
    % 3. else give nothing
    %  ------------------------------------------------
    if (cycle < phaseThree && active_RBC_transfusion == 0 && active_Crystalloid_infusion == 0)         
        % For control arm we specifically want xtalloid/RBC only given after 1L given
        if Total_Crystalloid_Infused(cycle-1) >= 1000

            % 1. Meets RBC inclusion criteria
            % 2. Less than 2 RBCs given
            % 3. RBCs available
            % --> Result == give rapid RBC infusion
            if (RBC_inclusion(cycle) == 1 && tmp_rbc <= 2) ...
                    && ScenePatients_giveRBCvsCrystalloid(tmp_rbc) == 0                
                TimePerBagIdx = cycle+TimePerBag-1;
                give_rbc(cycle:TimePerBagIdx) = [repmat(rbc_pulse, [1,1])]' ;
                end_RBC_infusion = TimePerBagIdx;

            % 1. Meets RBC inclusion criteria
            % 2. RBCs unavailable
            % --> Result == give rapid Crystalloid infusion
            elseif (RBC_inclusion(cycle) == 1 ...
                    && ScenePatients_giveRBCvsCrystalloid(tmp_rbc) == 1) ...
                    && Total_Crystalloid_Infused(cycle-1) <= control_arm_IQR_xtal_max

                % % Bolus'd Next bag -----
                % TimePerBagIdx = cycle+TimePerCrystalloid-1;
                % give_crystalloid(cycle:TimePerBagIdx) = CrystalloidBolus;
                % % end_crystalloid_infusion = cycle+TimePerBag*sectomin;
                % end_crystalloid_infusion = TimePerBagIdx;
                
                % Dont bolus the next bag --------
                crystalloid_mlmin = crystalloid_bag_volume / Crystalloid_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
                num_xtalloid_give = 1;
                total_xtaloid_vol = num_xtalloid_give * crystalloid_bag_volume;
                end_crystalloid_infusion = cycle+ceil(total_xtaloid_vol/crystalloid_mlmin)*sectomin;
                give_crystalloid(cycle:end_crystalloid_infusion) = 1;
                active_Crystalloid_infusion = 1;

            % 1. DOES NOT meet RBC criteria -
            % 2. Give KVO speed for crystalloid infusion only if <1000 ml
            elseif RBC_inclusion(cycle) == 0 ...
                    && Total_Crystalloid_Infused(cycle-1) <= control_arm_IQR_xtal_max
                % RBCPlasma_Prehosp_flowspeed == 3-5 min per bag == High volume/Rapid infuser
                % Crystalloid_flowspeed == 10 min per bag == Keep vein open "KVO" speed
                % crystalloid_mlmin = crystalloid_bag_volume / RBCPlasma_Prehosp_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
                crystalloid_mlmin = crystalloid_bag_volume / Crystalloid_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
                num_xtalloid_give = 1;
                total_xtaloid_vol = num_xtalloid_give * crystalloid_bag_volume;
                end_crystalloid_infusion = cycle+ceil(total_xtaloid_vol/crystalloid_mlmin)*sectomin;
                give_crystalloid(cycle:end_crystalloid_infusion) = 1;
                active_Crystalloid_infusion = 1;
            else
                give_rbc(cycle) = 0;
                give_crystalloid(cycle)=0;
            end % end of RBC inclusion criteria
        end % end of if crystalloid >= 1000
    end % end of cycle < phaseThree + active RBC transfusion



% -----------------------------------------------
% -----------------------------------------------
% -------------- Intervention/Plasma Arm --------------------
% -----------------------------------------------
% -----------------------------------------------

% Intervention arm and less than 2 plasma units have been given 
% tmp_plasma set to 2 at the selection of the FIRST plasma unit
% tmp_plasma set to 3 right at selection of the SECOND plasma unit
elseif ControlVsPlasma == 1 && tmp_plasma <= 2

% ------------------------------------
% ------ Give Plasma -----------------
% ------------------------------------

% Inclusion Criteria && Exclusion criteria
% Inclusion: --------------------------------------------
    % 1. Blunt or penetrating injured patients being transported from scene or referral hospital to PAMPer site 
    % AND
    % 2. Systolic blood pressure below 90mmHg AND tachycardia>108 at scene, or at outside hospital or during transport.
    % OR
    % 3. Systolic blood pressure below 70mmHg at scene, or outside hospital or during transport
% Exclusion: --------------------------------------------
    % Age >90 or Age < 18
    % (all others are not modeled, i.e. known prisoner or known pregnancy)

    % ---------------------------------------------
    % --- First do patients meet the criteria ---------
    % PAMPer_Criteria(cycle) = ( SBP(cycle) < 90 && HR(cycle) > 108 ) || (SBP(cycle) < 70) && (Age > 18 && Age < 90);
    Inclusion1 = (SBP(cycle)<90 && HR(cycle)>108);
    Inclusion2 = (SBP(cycle)<70);
    Inclusion3 = (Age>=18 && Age<=90); % really an exclusion criteria
    PAMPer_Criteria(cycle) = (Inclusion1 || Inclusion2) && Inclusion3;
    
    % ---------------------------------------------
    % ---------------------------------------------


    %  ------------------------------------------------
    %  check if actively giving Plasma
    %  ------------------------------------------------
    % For a place holder I need to skip the first time point when plasma
    % isn't immediately given as EMS arrives
    active_Plasma_transfusion = 0;
    if (pulse_blood_expanded(cycle, 2) == 1) || (cycle > phaseTwo + sectomin && cycle <= end_plasma_infusion) % account for time to change the bag
        active_Plasma_transfusion = 1;  % placeholder to indicate that a transfusion is given
    end

    %  ------------------------------------------------
    % Now: if not active transfusion & we meet criteria
    % 
    % 1. Give 2 units of plasma
    % 2. If we meet inclusion + RBC unavailable -> give 500 ml crystalloid bolus
    % 3. else give nothing
    %  ------------------------------------------------
    if (cycle < phaseThree && active_Plasma_transfusion == 0) 
            if (PAMPer_Criteria(cycle) == 1) 
                give_plasma(cycle:(cycle+2*TimePerBag-1)) = [repmat(plasma_pulse,[1,2])]' ; 
                end_plasma_infusion = cycle + 2*TimePerBag - 1;
            end % end of RBC inclusion criteria
    end % end of cycle < phaseThree + active RBC transfusion


% -------------------------------------------------------------------
% Plasma arm & Currently giving 2nd plasma Unit (Do nothing, let plasma finish)
elseif ControlVsPlasma == 1 && tmp_plasma > 2 && cycle < end_plasma_infusion
    % ==========================================
    % PLASMA ARM — PLASMA STILL RUNNING
    % ==========================================
    % nothing happens at this stage until plasma units are finished

% -------------------------------------------------------------------
% -------------------------------------------------------------------
% Intervention arm, but 2nd plasma unit is finished (now give X-taloid or RBC)
elseif ControlVsPlasma == 1 && tmp_plasma > 2 && cycle >= end_plasma_infusion
    % ==========================================
    % PLASMA ARM — PLASMA FINISHED
    % ==========================================


RBC_inclusion(cycle) = (SBP(cycle)<90 || HR(cycle) > 120 || tissue_lactate(cycle) >= 4 || shockindex(cycle) > 0.9 ) || (InterfacilityTransport_giveRBC == 1) ;

%  ------------------------------------------------
% First check if actively giving crystalloid fluids
%  ------------------------------------------------
active_Crystalloid_infusion = 0;
if (give_crystalloid(cycle) == 1 && cycle <= end_crystalloid_infusion)
    active_Crystalloid_infusion = 1;
end

%  ------------------------------------------------
%  check if actively giving RBC
%  ------------------------------------------------
active_RBC_transfusion = 0;
% if pulse_blood_expanded(cycle,1) == 1 || pulse_blood_expanded(cycle-2*sectomin, 1) == 0 && cycle <= end_RBC_infusion % account for time to change the bag
if (pulse_blood_expanded(cycle,1) == 1 && cycle <= end_RBC_infusion) % account for time to change the bag
    active_RBC_transfusion = 1;  % placeholder to indicate that a transfusion is given
end

%  ------------------------------------------------
% Now: if not active transfusion & 1L bolus already given switch to PAMPER GDT therapy
% 
% 1. If we meet inclusion + RBC available (scenepatients variable) -> give RBC
% 2. If we meet inclusion + RBC unavailable -> give 500 ml crystalloid bolus
% 3. else give nothing
%  ------------------------------------------------
if (cycle < phaseThree && active_RBC_transfusion == 0 && active_Crystalloid_infusion == 0) 
        
    % if Total_Crystalloid_Infused(cycle) >= 1000

    % 1. Transfuse if meet RBC criteria -
    % 2. ScenePatients_giveRBCvsCrystalloid == availability to give RBC vs. crystalloid
        if (RBC_inclusion(cycle) == 1 && tmp_rbc <= 2) && ScenePatients_giveRBCvsCrystalloid(tmp_rbc) == 0
            TimePerBagIdx = cycle+TimePerBag-1;
            give_rbc(cycle:TimePerBagIdx) = [repmat(rbc_pulse, [1,1])]' ;
            end_RBC_infusion = TimePerBagIdx;
    
    % 1. Transfuse if meet RBC criteria -
    % 2. Giving crystalloid (RBC not availabile) 
    % 3. Give **rapid infusion of xtalloid** but limit rapid infusion to ~1250 ml
        elseif (RBC_inclusion(cycle) == 1 && ScenePatients_giveRBCvsCrystalloid(tmp_rbc) == 1) ...
                ... % && tmp_rbc <= 2 && Total_Crystalloid_Infused(cycle-1) < Intervention_arm_IQR_xtal_max
                ... % Only give first unit as a bolus
                && tmp_rbc <= 2 && Total_Crystalloid_Infused(cycle-1) < crystalloid_bag_volume
            TimePerBagIdx = cycle+TimePerCrystalloid-1;
            give_crystalloid(cycle:TimePerBagIdx) = CrystalloidBolus;
            end_crystalloid_infusion = TimePerBagIdx;
        
    % 1. DOES NOT meet RBC criteria -
    % 2. Give KVO speed for crystalloid infusion only if <1000 ml
        elseif RBC_inclusion(cycle) == 0 && Total_Crystalloid_Infused(cycle-1) <= Intervention_arm_IQR_xtal_max
                % RBCPlasma_Prehosp_flowspeed == 3-5 min per bag == High volume/Rapid infuser
                % Crystalloid_flowspeed == 10 min per bag == Keep vein open "KVO" speed
                % crystalloid_mlmin = crystalloid_bag_volume / RBCPlasma_Prehosp_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
                crystalloid_mlmin = crystalloid_bag_volume / Crystalloid_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
                num_xtalloid_give = 1;
                total_xtaloid_vol = num_xtalloid_give * crystalloid_bag_volume;
                end_crystalloid_infusion = cycle+ceil(total_xtaloid_vol/crystalloid_mlmin)*sectomin;
                give_crystalloid(cycle:end_crystalloid_infusion) = 1;
                active_Crystalloid_infusion = 1;
        else
            give_rbc(cycle) = 0;
            give_crystalloid(cycle)=0;
        end % end of RBC inclusion criteria
    % end % end of if crystalloid >= 1000
end % end of cycle < phaseThree + active RBC transfusion



% --------------------------------------------------------------
% --------------------------------------------------------------
end % end of ControlVsPlasma
% --------------------------------------------------------------
% --------------------------------------------------------------



% --------------------------------------------------------------
% --------------------------------------------------------------
% -- Account for any RBC that would be continued as you transition to the ED --------
% --------------------------------------------------------------
% --------------------------------------------------------------

% ex. if @ t = 55min start transfusion, and pt arrives at ED at t=60
% current time = 59.9 - 55 = round(4.9) = 5 min
% 5 min @ ~50ml/min = 250ml
% Vol Remaining = TotalVolRBC - VolTransfused

Time2TransfuseED = 0;
if cycle == phaseThree && active_RBC_transfusion == 1
    
    % Find the cycle at which this transfusion started
    start_RBC_infusion = find( ...
        pulse_blood_expanded(1:end-1,1) == 0 & ...
        pulse_blood_expanded(2:end,1) == 1, ...
        1, 'last') + 1;
    % Calculate how long this infusion has been occurring (in seconds)
    PreHospFlowTime = round( (cycle - start_RBC_infusion) ) ;
    % Calculate the ml per min of this infusion (ml per sec)
    rbc_mlpermin_EMS = mlper_rbc / (RBCPlasma_Prehosp_flowspeed * sectomin);
    % How much vol was transfused + how much remaining?
    VolTransfused =  PreHospFlowTime * rbc_mlpermin_EMS; 
    VolRemaining = mlper_rbc - VolTransfused;
    % Calc how much time left to transfuse
    % volume remaining (ml) / (flow speed in ED ml/min) = Time2Transfuse (min)
    Time2TransfuseED = floor(VolRemaining / (mlper_rbc/ED_flowspeed) );
    % Convert minutes to seconds
    rbc_rate3A = [ones(1, Time2TransfuseED*60), zeros(1,TimeToChangeBag*sectomin)]; 
end

% ---------
% ---- Then update pulse blood to give 2 units of RBC at the ED -----
% ---------
% Unit is not carried over from the Prehosp. phase
if cycle == phaseThree && Time2TransfuseED == 0
    rbc_rate3A = rbc_ED_pulse;
    TimePerInfusion_ED = 2*length(rbc_rate3A);
    give_rbc(cycle:cycle+TimePerInfusion_ED-1) = [repmat(rbc_rate3A, [1,2])]' ;
elseif cycle == phaseThree && Time2TransfuseED > 0
    % Unit is carried over from prehospital phase + 2 additional units
    rbc_rate3B = rbc_ED_pulse;
    TimePerInfusion_ED = 2 * length(rbc_rate3B);

    % Finish carry over unit
    EndOfCarryover = cycle + length(rbc_rate3A);
    give_rbc(cycle:EndOfCarryover) = [repmat(rbc_rate3A, [1,1])]' ;
    % Give 2 more units
    give_rbc(EndOfCarryover:(cycle+TimePerInfusion_ED-1)) = [repmat(rbc_rate3B, [1,2])]' ;
end


% ------------------------------------
% ------ Start of Give Platelet ----------
% ------------------------------------

give_platelet(cycle)=0;

% ------------------------------------
% ------ End of Give Platelet ----------
% ------------------------------------
   

% ---------------------------------
% Start of give_WB (if WB GDT module) -------------------------------
% ---------------------------------

give_wb(cycle)=0;

% ------------------------------------
% ------ End of Give WB ----------
% ------------------------------------
   
    
% --------------------------------------------------------------------
% --------------------------------------------------------------------
% Updated Pulse Blood Table
% --------------------------------------------------------------------
% --------------------------------------------------------------------

    pulse_blood_expanded(1:duration,1) = give_rbc ;
    pulse_blood_expanded(1:duration,2) = give_plasma ;
    pulse_blood_expanded(1:duration,3) = give_platelet ;
    pulse_blood_expanded(1:duration,4) = give_wb ;

    % Update the "prodnum" variable to give the next blood product for the
    % patient
        
    % First check to see if a new product was given -----------
    rb1 = pulse_blood_expanded(cycle-1,1) ;
    rb2 = pulse_blood_expanded(cycle,1) ;
    plas1 = pulse_blood_expanded(cycle-1,2) ;
    plas2 = pulse_blood_expanded(cycle,2) ;
    plt1 = pulse_blood_expanded(cycle-1,3) ;
    plt2 = pulse_blood_expanded(cycle,3) ;
    wb1 = pulse_blood_expanded(cycle-1,4) ;
    wb2 = pulse_blood_expanded(cycle,4) ; 

    if (rb1 == 0 && rb2 == 1)
        tmp_rbc = tmp_rbc + 1 ;
    end
    if (plas1 == 0 && plas2 == 1)
        tmp_plasma = tmp_plasma + 1 ;
    end
    if (plt1 == 0 && plt2 == 1)
        tmp_plt = tmp_plt + 1 ;
    end
    if (wb1 == 0 && wb2 == 1)
        tmp_wb = tmp_wb + 1 ;
    end


    % ------------------------------------------------------------------
    % ----------- Return key values of this function ----------------
    % ------------------------------------------------------------------

    % Return "pulseblood" table
    prod.pulse_blood_expanded = pulse_blood_expanded;

    % Return "prodnum" table w/ pulse_blood table with new blood product
    % I evaluate this every 60 sec ---> should be cycle+60
    index_to_next_pamper = cycle: cycle + Minute*sectomin - 1;
    

    % rbcprodnum(:,cycle) = pulse_blood_expanded(cycle,1) * RBCmatrix(:,tmp_rbc) ;
    % plasprodnum(:,cycle) = pulse_blood_expanded(cycle,2) * Plasmamatrix(:,tmp_plasma) ;
    % pltprodnum(:,cycle) = pulse_blood_expanded(cycle,3) * Plateletmatrix(:,tmp_plt) ;
    % wbprodnum(:,cycle) = pulse_blood_expanded(cycle,4) * WBmatrix(:,tmp_wb) ;

    rbcprodnum(:,index_to_next_pamper) = repmat(pulse_blood_expanded(cycle,1) * RBCmatrix(:,tmp_rbc), 1, length(index_to_next_pamper));
    plasprodnum(:,index_to_next_pamper) = repmat(pulse_blood_expanded(cycle,2) * Plasmamatrix(:,tmp_plasma), 1, length(index_to_next_pamper)) ;
    pltprodnum(:,index_to_next_pamper) = repmat(pulse_blood_expanded(cycle,3) * Plateletmatrix(:,tmp_plt), 1, length(index_to_next_pamper)) ;
    wbprodnum(:,index_to_next_pamper) = repmat(pulse_blood_expanded(cycle,4) * WBmatrix(:,tmp_wb), 1, length(index_to_next_pamper)) ;


    if cycle == phaseThree && Time2TransfuseED == 0
        % Give first unit
        OneUnitLength = TimePerInfusion_ED/2;
        % rbcprodnum(:,cycle:cycle+OneUnitLength2) = pulse_blood_expanded(cycle:cycle+OneUnitLength-1,1) .* repmat(RBCmatrix(:, tmp_rbc), 1, 600) ;
        
        rbcprodnum(:, cycle:cycle+OneUnitLength-1) = ...
            RBCmatrix(:, tmp_rbc) .* pulse_blood_expanded(cycle:cycle+OneUnitLength-1, 1)';

        % Give 2nd unit
        Start2ndUnit = cycle + OneUnitLength;
        idx2 = Start2ndUnit : Start2ndUnit + OneUnitLength - 1;
        rbcprodnum(:,idx2) = RBCmatrix(:, tmp_rbc+1) .* pulse_blood_expanded(idx2,1)' ;
    elseif cycle == phaseThree && Time2TransfuseED > 0
        % Finish Unit
        Time2Finish = length(rbc_rate3A);
        idxF = cycle : cycle + Time2Finish - 1 ;
        rbcprodnum(:,idxF) = RBCmatrix(:, tmp_rbc) .* pulse_blood_expanded(idxF,1)';

        % Give first unit
        OneUnitLength = TimePerInfusion_ED/2;
        Start1stUnit = cycle+Time2Finish;
        idx1 = Start1stUnit : Start1stUnit + OneUnitLength - 1;
        rbcprodnum(:,idx1) = RBCmatrix(:, tmp_rbc) .* pulse_blood_expanded(idx1,1)' ;
        % Give 2nd unit
        OneUnitLength2 = TimePerInfusion_ED/2; % assuming time to give 2nd unit is the same
        Start2ndUnit = Start1stUnit+OneUnitLength2;
        idx2 = Start2ndUnit : Start2ndUnit + OneUnitLength - 1;
        % rbcprodnum(:,Start2ndUnit:Start2ndUnit+OneUnitLength) = RBCmatrix(:, tmp_rbc+1) .* pulse_blood_expanded(idx2,1)';
        rbcprodnum(:,idx2) = RBCmatrix(:, tmp_rbc+2) .* pulse_blood_expanded(idx2,1)'; % claude fixed

    end

    prod.rbc = rbcprodnum;
    prod.plas = plasprodnum;
    prod.plt = pltprodnum;
    prod.wb  = wbprodnum;

    % Return Unit Number
    prod.rbc_num = tmp_rbc;
    prod.plas_num = tmp_plasma;
    prod.plt_num = tmp_plt;
    prod.wb_num  = tmp_wb;

    prod.give_rbc = give_rbc;
    prod.give_plasma = give_plasma;
    prod.give_platelet = give_platelet;
    prod.give_wb = give_wb;

    prod.give_crystalloid = give_crystalloid;

    % save includsion/exclusion criteria qualification:
    prod.RBC_inclusion = RBC_inclusion;
    prod.PAMPer_Criteria = PAMPer_Criteria;

    prod.active_Crystalloid_infusion = active_Crystalloid_infusion;
    prod.active_RBC_transfusion = active_RBC_transfusion;
    prod.active_Plasma_transfusion = active_Plasma_transfusion;
    prod.end_crystalloid_infusion = end_crystalloid_infusion;
    prod.end_RBC_infusion = end_RBC_infusion;
    prod.end_plasma_infusion = end_plasma_infusion;

end



% % -------------------------------------------------------------------------
% % Uncheck the following function to double check pulseblood table is
% % correctly defined -----
% % -------------------------------------------------------------------------
% xaxis_dttime = 1:1:duration;
% timepoints2plot = [phaseOne, phaseTwo, phaseThree, phaseFour, phaseFourB, phaseFive] ; 
% subplot(2,3,1);
% dataplottedfg406sb1 = 'pulse_blood_expanded RBC vs. Time' ;
% plot(xaxis_dttime(1:duration),pulse_blood_expanded(1:duration,1)) ;
% title(dataplottedfg406sb1) ;
% xlabel('iterations'),ylabel('pulse_blood_expanded RBC') ;
% ylim([0 2]) ;
% BleedingPhaseMarker_nolegend(dataplottedfg406sb1, timepoints2plot(1), timepoints2plot(2), timepoints2plot(3), timepoints2plot(4), timepoints2plot(5), timepoints2plot(6)) ;
% hold on
% subplot(2,3,2);
% dataplottedfg406sb2 = 'pulse_blood_expanded Plasma vs. Time' ;
% plot(xaxis_dttime(1:duration),pulse_blood_expanded(1:duration,2)) ;
% title(dataplottedfg406sb2) ;
% xlabel('iterations'),ylabel('pulse_blood_expanded Plasma') ;
% ylim([0 2]);
% BleedingPhaseMarker_nolegend(dataplottedfg406sb2, timepoints2plot(1), timepoints2plot(2), timepoints2plot(3), timepoints2plot(4), timepoints2plot(5), timepoints2plot(6)) ;
% hold on
% subplot(2,3,3);
% dataplottedfg406sb3 = 'pulse_blood_expanded Platelet vs. Time' ;
% plot(xaxis_dttime(1:duration),pulse_blood_expanded(1:duration,3)) ;
% title(dataplottedfg406sb3) ;
% xlabel('iterations'),ylabel('pulse_blood_expanded Platelet') ;
% ylim([0 2]);
% BleedingPhaseMarker_nolegend(dataplottedfg406sb3, timepoints2plot(1), timepoints2plot(2), timepoints2plot(3), timepoints2plot(4), timepoints2plot(5), timepoints2plot(6)) ;
% hold on
% subplot(2,3,4);
% dataplottedfg406sb4 = 'pulse_blood_expanded WB vs. Time' ;
% plot(xaxis_dttime(1:duration),pulse_blood_expanded(1:duration,4)) ;
% title(dataplottedfg406sb4) ;
% xlabel('iterations'),ylabel('pulse_blood_expanded WB') ;
% ylim([0 2]);
% BleedingPhaseMarker_nolegend(dataplottedfg406sb4, timepoints2plot(1), timepoints2plot(2), timepoints2plot(3), timepoints2plot(4), timepoints2plot(5), timepoints2plot(6)) ;
% hold on
% hold on
% subplot(2,3,5);
% dataplottedfg406sb4 = 'pulse_blood_expanded MTP vs. Time' ;
% plot(xaxis_dttime(1:duration),give_MTP(1:duration)) ;
% title(dataplottedfg406sb4) ;
% xlabel('iterations'),ylabel('give MTP') ;
% ylim([0 2]);
% BleedingPhaseMarker_nolegend(dataplottedfg406sb4, timepoints2plot(1), timepoints2plot(2), timepoints2plot(3), timepoints2plot(4), timepoints2plot(5), timepoints2plot(6)) ;
% hold on
% set(gcf, 'Position',  [100, 100, 1280, 720])
% subplot(2,3,6);
% dataplottedfg406sb4 = 'Crystalloid vs. Time' ;
% plot(xaxis_dttime(1:duration),give_crystalloid(1:duration)) ;
% title(dataplottedfg406sb4) ;
% xlabel('iterations'),ylabel('give crystalloid') ;
% ylim([0 2]);
% BleedingPhaseMarker_nolegend(dataplottedfg406sb4, timepoints2plot(1), timepoints2plot(2), timepoints2plot(3), timepoints2plot(4), timepoints2plot(5), timepoints2plot(6)) ;
% hold on
% set(gcf, 'Position',  [100, 100, 1280, 720])
% % -------------------------------------------------------------------------
% % -------------------------------------------------------------------------