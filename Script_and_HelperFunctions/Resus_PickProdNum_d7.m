function ResusCustom =  Resus_PickProdNum_d6(equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
    phaseFourB, phaseFive, phaseSix, duration, sectomin, ...
    wb_numProdPreHosp, rbc_PreHosp, plasma_PreHosp, ...
    WB_total_transfused, ...
    number_of_MTPs, rbc_in_MTP, plasma_in_MTP, platlets_in_MTP, ...
    mlper_rbc, mlper_plasma, mlper_plt, ...
    WB_Prehosp_flowspeed, RBCPlasma_Prehosp_flowspeed, ...
    ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag)

% -------------------------------------------------------
% -------------------------------------------------------
% Define pulse_blood_expanded table ---------------------------------
% In this section I define the times at which blood products are given
% pulse_blood_expanded is a table of 0s and 1s for when blood product is
% given
% -------------------------------------------------------
% -------------------------------------------------------

% -------------------------------------------------------
% This is pulse_blood_table for:
% User defined pulse blood table
% -------------------------------------------------------

plasma_Prehosp_flowspeed = RBCPlasma_Prehosp_flowspeed ;
rbc_Prehosp_flowspeed = RBCPlasma_Prehosp_flowspeed;

% ---------------------------------------------
% ---------------------------------------------
% commment out below if troubleshooting: ---------
% ---------------------------------------------
% ---------------------------------------------

% sectomin=1;
% % sectomin=60;
% equilibrationA=2 *sectomin;
% equilibrationB=5 *sectomin;
% equilibrationC=10 *sectomin;
% 
%   phaseOne = equilibrationC;
%   ConstantBleed=5*sectomin + phaseOne;
%   phaseTwo=10*sectomin + phaseOne;
%   phaseThree=30 *sectomin + phaseOne;
%   phaseFour= 60 *sectomin + phaseOne;
%   phaseFourB = 81 *sectomin + phaseOne;
%   phaseFive= 180 *sectomin + phaseOne;
%   phaseSix = 240 *sectomin + phaseOne;
%   duration = 240*sectomin + phaseOne;
% 
% TimeToChangeBag=2;
% OR_TimeToChangeBag=1;
% 
% WB_total_transfused = 0;
% 
% number_of_MTPs=2;
% rbc_in_MTP=6;
% plasma_in_MTP=6;
% % 
% % rbc_in_MTP=2;
% % plasma_in_MTP=4;
% 
% platlets_in_MTP=1;
% 
% mlper_rbc = 378;
% mlper_plasma = 234;
% mlper_plt = 345;
% 
% WB_Prehosp_flowspeed = 12 ;
% rbc_Prehosp_flowspeed = 12 ;
% plt_Prehosp_flowspeed = 10 ;
% % 
% ED_flowspeed = 8 ;
% OR_flowspeed = 6 ;
% Recovery_flowspeed = 12 ;
% 
% wb_numProdPreHosp = 0;
% % wb_numProdPreHosp = 1;
% 
% rbc_PreHosp = 0;
% % rbc_PreHosp = 1;
% 
% plasma_PreHosp = 0;
% % plasma_PreHosp = 1;

% ---------------------------------------------
% ---------------------------------------------
% commment out above if troubleshooting: ---------
% ---------------------------------------------
% ---------------------------------------------

Time2EMS_Arrival=phaseTwo-phaseOne;

start_bleed = equilibrationC ;

pulse_blood_expanded = NaN(duration,4);
 
% define pulse table for of red blood cells, plasma and platlets
% matrix is 4 col (each BP), "240 minutes" + "equiliibration" rows
give_rbc = zeros(duration,1);
give_plasma = zeros(duration,1);
give_platelet = zeros(duration,1);
give_wb = zeros(duration,1);
give_MTP = zeros(duration,1);
 
rbc_total_transfused = number_of_MTPs*rbc_in_MTP;
plasma_total_transfused = number_of_MTPs*plasma_in_MTP;
plt_total_transfused=number_of_MTPs*platlets_in_MTP;

MTP_counter=0;
rbc_counter=0;
plasma_counter=0;
platelet_counter=0;

% -------------------------------------------------------
% -------- Define Whole Blood pulse table ---------------
% -------------------------------------------------------
 
mlperWB = 540;

% Initialize rate of WB
wb_rate1 = 0; % Rate during phaseOne-Two (preEMS)
wb_rate2 = 0; % Rate during phaseTwo-Three (EMS)
wb_rate3A = 0; % Rate during phaseThree-Four (ED)
wb_rate3B = 0; % Rate during phaseThree-Four (ED)
wb_rate3C = 0; % Rate during phaseThree-Four (ED)
wb_rate4A = 0;  % Rate during phase Four-Five (OR)
wb_rate4B = 0;  % Rate during phase Four-Five (OR)
wb_rate4C = 0;  % Rate during phase Four-Five (OR)
wb_rate5A = 0;  % Rate during phase Recovery
wb_rate5B = 0;  % Rate during phase Recovery

NumtransitionProducts = 0;

OutOfWB = 0;

% ---------
% ---- Step 1A: Define Rate and number of products given PreEMS (Rate1) -----
% ---------
 
wb_rate1 = 0; % Rate during phaseOne-Two (preEMS)
 
% ---------
% ---- Step 1B: Define Rate and number of products given Prehospital -----
% ---------
 
PreHosp_flowtime = phaseThree - phaseTwo;
 
if wb_numProdPreHosp == 0
   wb_rate2A=zeros(1, PreHosp_flowtime);
   WB_mlpermin_EMS = mlperWB / (WB_Prehosp_flowspeed * sectomin);
   wb_numProdPreHosp = 0;
   TimeRemainder_PreHosp = 0;
   wb_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   PreHosp_to_ED = 0;
else
  wb_rate2A=[ones(1, WB_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
  WB_mlpermin_EMS = mlperWB / (WB_Prehosp_flowspeed * sectomin);
  wb_numProdPreHosp = floor(PreHosp_flowtime / length(wb_rate2A));

  wb_Remaining_preHospital = WB_total_transfused;
    if wb_numProdPreHosp >= wb_Remaining_preHospital
        wb_numProdPreHosp = wb_Remaining_preHospital ; % # of blood products max remaining
        TimeRemainder_PreHosp = 0;
        wb_rate2B = ones(1, TimeRemainder_PreHosp);
        PreHosp_to_ED = 0;
    elseif wb_numProdPreHosp < wb_Remaining_preHospital
        wb_numProdPreHosp = wb_numProdPreHosp ; % # of blood products not changed
        TimeRemainder_PreHosp = (PreHosp_flowtime) - wb_numProdPreHosp * length(wb_rate2A);
        wb_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
    %  Calculate Products that is given as you transition to ED --------
        PreHosp_to_ED = mlperWB - TimeRemainder_PreHosp * WB_mlpermin_EMS;
    end
end % END of wb_numProdPreHosp == 0

% ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
if ~isempty(wb_rate2B) % numel = number of array elements
    NumtransitionProducts = NumtransitionProducts + 1;
end
 
% ---------
% ---- Second: Define Rate and number of products given in ED -----
% ---------
ED_flowtime = phaseFour - phaseThree;
WB_mlpermin_ED = mlperWB / (ED_flowspeed * sectomin);
EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / WB_mlpermin_ED);
 
% adjust ems to ED if there are no remaining bags
if EMS_to_ED_RemainingRate==0
    wb_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    %wb_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
else
    wb_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
end
  
wb_rate3B = [ones(1, ED_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
ED_flowtime_afterCarryOver = ED_flowtime - length(wb_rate3A);
wb_numProd_ED = floor(ED_flowtime_afterCarryOver / length(wb_rate3B));

%  Calculate Numb. of COMPLETE Products that are given in ED (up to max) --------
wb_Remaining_preED = WB_total_transfused - (wb_numProdPreHosp + NumtransitionProducts);
if wb_numProd_ED >= wb_Remaining_preED
    wb_numProd_ED = wb_Remaining_preED ; % # of blood products max remaining
    TimeRemainder_ED = 0;
    wb_rate3C = ones(1, TimeRemainder_ED);
elseif wb_numProd_ED < wb_Remaining_preED
    wb_numProd_ED = wb_numProd_ED ; % # of blood products not changed
    TimeRemainder_ED = ED_flowtime_afterCarryOver - wb_numProd_ED * length(wb_rate3B);
    wb_rate3C = ones(1, TimeRemainder_ED);
end

ED_to_OR = mlperWB - TimeRemainder_ED * WB_mlpermin_ED;
% If transfusion perfectly timed with phase transition
if ED_to_OR == mlperWB
    ED_to_OR = 0;
end
 
% ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
if ~isempty(wb_rate3C)
    NumtransitionProducts = NumtransitionProducts + 1;
end
 

% ----------
% --- Step 3B: Once we run out of WB find index to now switch to RBC -----
% ----------
wb_Remaining_Products = WB_total_transfused - (wb_numProdPreHosp + wb_numProd_ED + NumtransitionProducts);
if wb_Remaining_Products == 0 && OutOfWB == 0
    vec2A = repmat(wb_rate2A, 1, wb_numProdPreHosp);
    vec2B = repmat(wb_rate2B, 1, 1);
    vec3A = repmat(wb_rate3A, 1, 1);
    vec3B = repmat(wb_rate3B, 1, wb_numProd_ED);
    vec3C = repmat(wb_rate3C, 1, 1);
 
% Check which rates are not empty
isEmpty = [isempty(wb_rate2A), isempty(wb_rate2B), isempty(wb_rate3A), isempty(wb_rate3B), isempty(wb_rate3C)];
 
% Create vectors for each rate
wb_vecs = {repmat(wb_rate2A, 1, wb_numProdPreHosp), repmat(wb_rate2B, 1, 1) ...
        repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1) };
    
% Initialize the temp vector for updating rates
wb_LastProductIndex_tmp=0;
 
% Set the values based on non-empty rates
for i = find(~isEmpty)
    wb_LastProductIndex_tmp = [wb_LastProductIndex_tmp, wb_vecs{i}];
end

%  Remove the 0 in give_wb initialization
wb_LastProductIndex_tmp = wb_LastProductIndex_tmp(2:length(wb_LastProductIndex_tmp));

wb_LastProductIndex = start_bleed+Time2EMS_Arrival + PreHosp_flowtime + length(wb_LastProductIndex_tmp);
% wb_LastProductIndex = start_bleed+Time2EMS_Arrival + PreHosp_flowtime + length(wb_LastProductIndex_tmp) - TimeToChangeBag;

% RECORD that you have now run out of WB
OutOfWB =1;

end % END of wb_Remaining_Products == 0


% ---------
% ---- 4th: Define Rate and number of products given in OR -----
% ---------
OR_flowtime = phaseFive - phaseFour;
mlperminWB_OR = mlperWB / (OR_flowspeed * sectomin);
ED_to_OR_RemainingRate = ceil(ED_to_OR / mlperminWB_OR); % Round up for remaining time (ex. 2.2min rounds up to 3 total minutes)
 
% adjust ED to OR if there are no remaining bags
if ED_to_OR_RemainingRate==0
    wb_rate4A = [ones(1, ED_to_OR_RemainingRate * sectomin), zeros(1, ED_to_OR_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
else
    wb_rate4A = [ones(1, ED_to_OR_RemainingRate), zeros(1, OR_TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
end
 
wb_rate4B = [ones(1, OR_flowspeed * sectomin), zeros(1, OR_TimeToChangeBag * sectomin)]; 
OR_flowtime_afterCarryOver = OR_flowtime - length(wb_rate4A);
wb_numProd_OR = floor(OR_flowtime_afterCarryOver / length(wb_rate4B));
 
wb_Remaining_preOR = WB_total_transfused - (wb_numProdPreHosp + wb_numProd_ED + NumtransitionProducts);
if wb_numProd_OR >= wb_Remaining_preOR
    wb_numProd_OR = wb_Remaining_preOR ; % # of blood products max remaining
    TimeRemainder_OR = 0;
    wb_rate4C = ones(1, TimeRemainder_OR);
elseif wb_numProd_OR < wb_Remaining_preOR
    wb_numProd_OR = wb_numProd_OR ; % # of blood products not changed
    TimeRemainder_OR = OR_flowtime_afterCarryOver - wb_numProd_OR * length(wb_rate4B);
    wb_rate4C = ones(1, TimeRemainder_OR);
end
 
OR_to_recovery = mlperWB - TimeRemainder_OR * mlperminWB_OR;
 
% If transfusion perfectly timed with phase transition
if OR_to_recovery == mlperWB
    OR_to_recovery = 0;
end
 
% ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
if ~isempty(wb_rate4C)
    NumtransitionProducts = NumtransitionProducts + 1;
end
 

% ----------
% --- 4B: Once we run out of WB find index to now switch to RBC -----
% ----------
wb_Remaining_Products = WB_total_transfused - (wb_numProdPreHosp + wb_numProd_ED + wb_numProd_OR + NumtransitionProducts);
if wb_Remaining_Products == 0 && OutOfWB == 0
    vec2A = repmat(wb_rate2A, 1, wb_numProdPreHosp);
    vec2B = repmat(wb_rate2B, 1, 1);
    vec3A = repmat(wb_rate3A, 1, 1);
    vec3B = repmat(wb_rate3B, 1, wb_numProd_ED);
    vec3C = repmat(wb_rate3C, 1, 1);
    vec4A = repmat(wb_rate4A, 1, 1);
    vec4B = repmat(wb_rate4B, 1, wb_numProd_OR);
    vec4C = repmat(wb_rate4C, 1, 1);
 
% Check which rates are not empty
isEmpty = [isempty(wb_rate2A), isempty(wb_rate2B), isempty(wb_rate3A), isempty(wb_rate3B), isempty(wb_rate3C), ...
    isempty(wb_rate4A), isempty(wb_rate4B), isempty(wb_rate4C)];
 
% Create vectors for each rate
wb_vecs = {repmat(wb_rate2A, 1, wb_numProdPreHosp), repmat(wb_rate2B, 1, 1) ...
           repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1), ...
           repmat(wb_rate4A, 1, 1), repmat(wb_rate4B, 1, wb_numProd_OR), repmat(wb_rate4C, 1, 1)};
    
% Initialize the temp vector for updating rates
wb_LastProductIndex_tmp=0;
 
% Set the values based on non-empty rates
for i = find(~isEmpty)
    wb_LastProductIndex_tmp = [wb_LastProductIndex_tmp, wb_vecs{i}];
end

%  Remove the 0 in give_wb initialization
wb_LastProductIndex_tmp = wb_LastProductIndex_tmp(2:length(wb_LastProductIndex_tmp));

% wb_LastProductIndex = start_bleed+Time2EMS_Arrival + PreHosp_flowtime + length(wb_LastProductIndex_tmp);
wb_LastProductIndex = start_bleed+Time2EMS_Arrival + PreHosp_flowtime + ED_flowtime + length(wb_LastProductIndex_tmp);

% RECORD that you have now run out of WB
OutOfWB =1;

end

% ---------
% ---- Step 5: Calculate any remaining blood products and give during recovery phase -----
% ---------
 
wb_numProd_Recovery = WB_total_transfused - (wb_numProdPreHosp + wb_numProd_ED + wb_numProd_OR + NumtransitionProducts);
mlperminWB_Recovery = mlperWB / (Recovery_flowspeed * sectomin);
OR_to_Recovery_RemainingRate = ceil(OR_to_recovery / mlperminWB_Recovery);
 
% adjust OR to recovery if there are no remaining bags
if OR_to_Recovery_RemainingRate==0
    wb_rate5A = [ones(1, OR_to_Recovery_RemainingRate * sectomin), zeros(1, OR_to_Recovery_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
else
    wb_rate5A = [ones(1, OR_to_Recovery_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 8min = 67.5ml/min
end
 
if wb_numProd_Recovery==0
    wb_rate5B = [ones(1, wb_numProd_Recovery * sectomin), zeros(1, wb_numProd_Recovery * sectomin)];  % blood given at 378ml / 6min = 63ml/min
else
    wb_rate5B = [ones(1, Recovery_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 6min = 90ml/min
end
 
Recovery_flowtime_afterCarryOver = wb_numProd_Recovery * length(wb_rate5B);
TimeRemainder_Recovery = duration - wb_numProd_Recovery * length(wb_rate5B);
 
 
% ---------
% ---- Step 6: Update Pulse Blood Table -----
% ---------
 
% WB_end = equilibrationB + PreHosp_flowtime ...
%         + length(wb_rate3A) + (wb_numProd_ED * length(wb_rate3B)) + length(wb_rate3C) ...
%         + length(wb_rate4A) + (wb_numProd_OR * length(wb_rate4B)) + length(wb_rate4C) ...
%         + length(wb_rate5A) + (wb_numProd_Recovery * length(wb_rate5B)) ;
 
% Create vectors for each rate
vec2A = repmat(wb_rate2A, 1, wb_numProdPreHosp);
vec2B = repmat(wb_rate2B, 1, 1);
vec3A = repmat(wb_rate3A, 1, 1);
vec3B = repmat(wb_rate3B, 1, wb_numProd_ED);
vec3C = repmat(wb_rate3C, 1, 1);
vec4A = repmat(wb_rate4A, 1, 1);
vec4B = repmat(wb_rate4B, 1, wb_numProd_OR);
vec4C = repmat(wb_rate4C, 1, 1);
vec5A = repmat(wb_rate5A, 1, 1);
vec5B = repmat(wb_rate5B, 1, wb_numProd_Recovery);
 
% Check which rates are not empty
isEmpty = [isempty(wb_rate2A), isempty(wb_rate2B), isempty(wb_rate3A), isempty(wb_rate3B), isempty(wb_rate3C), ... 
    isempty(wb_rate4A), isempty(wb_rate4B), isempty(wb_rate4C), isempty(wb_rate5A), isempty(wb_rate5B)];
 
% Create vectors for each rate
if wb_numProdPreHosp == 0 && WB_total_transfused == 0
wb_vecs = {repmat(wb_rate2A, 1, wb_numProdPreHosp), repmat(wb_rate2B, 1, 1) ...
        repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1), ...
        repmat(wb_rate4A, 1, 1), repmat(wb_rate4B, 1, wb_numProd_OR), repmat(wb_rate4C, 1, 1), ...
        repmat(wb_rate5A, 1, 1), repmat(wb_rate5B, 1, wb_numProd_Recovery)};
elseif wb_numProdPreHosp == 0 && WB_total_transfused > 0
wb_vecs = {repmat(wb_rate2A, 1, 1), repmat(wb_rate2B, 1, 1) ...
        repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1), ...
        repmat(wb_rate4A, 1, 1), repmat(wb_rate4B, 1, wb_numProd_OR), repmat(wb_rate4C, 1, 1), ...
        repmat(wb_rate5A, 1, 1), repmat(wb_rate5B, 1, wb_numProd_Recovery)};
else
wb_vecs = {repmat(wb_rate2A, 1, wb_numProdPreHosp), repmat(wb_rate2B, 1, 1) ...
        repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1), ...
        repmat(wb_rate4A, 1, 1), repmat(wb_rate4B, 1, wb_numProd_OR), repmat(wb_rate4C, 1, 1), ...
        repmat(wb_rate5A, 1, 1), repmat(wb_rate5B, 1, wb_numProd_Recovery)};
end


% Initialize the temp vector for updating rates
give_wb_result=0;
 
% Set the values based on non-empty rates
for i = find(~isEmpty)
    give_wb_result = [give_wb_result, wb_vecs{i}];
end
%  Remove the 0 in give_wb initialization
give_wb_result = give_wb_result(2:length(give_wb_result));

% Combine vectors based on conditions
PulsebloodStart=start_bleed+Time2EMS_Arrival;
give_wb(PulsebloodStart:(PulsebloodStart+length(give_wb_result)-1)) = give_wb_result ;


% -------------------------------------------------------
% -------------------------------------------------------
% -------------------------------------------------------
% Section 2: If/Else to set MTP transfusion
% if more RBCs vs plasma per MTP do path A
% else if more plasma vs RBC per MTP do path B
% -------------------------------------------------------
% -------------------------------------------------------
% -------------------------------------------------------


% -------------------------------------------------------
% PATH A: RBC > PLASMA in MTP unit
% -------------------------------------------------------
if rbc_in_MTP >= plasma_in_MTP

% -------------------------------------------------------
% ------- Define number RBC_pulse_Table -----------------
% -------------------------------------------------------
give_rbc = zeros(duration,1);
 
% Initialize rate of RBC
rbc_rate1 = 0; % Rate during phaseOne-Two (preEMS)
rbc_rate2 = 0; % Rate during phaseTwo-Three (EMS)
rbc_rate3A = 0; % Rate during phaseThree-Four (ED)
rbc_rate3B = 0; % Rate during phaseThree-Four (ED)
rbc_rate3C = 0; % Rate during phaseThree-Four (ED)
rbc_rate4A = 0;  % Rate during phase Four-Five (OR)
rbc_rate4B = 0;  % Rate during phase Four-Five (OR)
rbc_rate4C = 0;  % Rate during phase Four-Five (OR)
rbc_rate5A = 0;  % Rate during phase Recovery
rbc_rate5B = 0;  % Rate during phase Recovery
 
NumtransitionProducts = 0;
  
% ---------
% ---- Step 1A: Define Rate and number of products given PreEMS (Rate1) -----
% ---------
 
rbc_rate1 = 0; % Rate during phaseOne-Two (preEMS)
 
% ---------
% ---- Step 1B: Define Rate and number of products given Prehospital -----
% ---------
 
PreHosp_flowtime = phaseThree - phaseTwo;

if wb_LastProductIndex > phaseThree
   rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
   rbc_numProdPreHosp = 0;
   TimeRemainder_PreHosp = 0;
   rbc_rate2A=zeros(1, rbc_numProdPreHosp*rbc_Prehosp_flowspeed * sectomin);
   rbc_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   PreHosp_to_ED = 0;
else 
   if rbc_PreHosp == 0 
        rbc_rate2A=zeros(1, PreHosp_flowtime);
        rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
        rbc_numProdPreHosp = 0;
        TimeRemainder_PreHosp = 0;
        rbc_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
        PreHosp_to_ED = 0;
   % elseif rbc_PreHosp == 1 && number_of_MTPs==0
   %      rbc_rate2A=zeros(1, PreHosp_flowtime * sectomin);
   %      rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
   %      TimeRemainder_PreHosp = 0;
   %      rbc_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   %      PreHosp_to_ED = 0;
   else
        rbc_rate2A=[ones(1, rbc_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
        rbc_numProdPreHosp = floor(PreHosp_flowtime / length(rbc_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - rbc_numProdPreHosp * length(rbc_rate2A);
        rbc_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   %  Calculate Products that is given as you transition to ED --------
        PreHosp_to_ED = mlper_rbc - TimeRemainder_PreHosp * rbc_mlpermin_EMS;
   end
end

% ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
if ~isempty(rbc_rate2B) % numel = number of array elements
    NumtransitionProducts = NumtransitionProducts + 1;
end
 
% ---------
% ---- Second: Define Rate and number of products given in ED -----
% ---------

ED_flowtime = phaseFour - phaseThree;

ED_counter=1;


if wb_LastProductIndex > phaseFour
   rbc_EMS_to_ED_RemainingRate = 0;
   rbc_rate3A = ones(1, rbc_EMS_to_ED_RemainingRate);  % 540ml / 8min = 67.5ml/min    
   rbc_rate3B=zeros(1, ED_flowtime * sectomin);
   rbc_numProd_ED = 0;
   rbc_TimeRemainder_ED = 0;
   rbc_rate3C = ones(1, rbc_TimeRemainder_ED);  % 540ml / 8min = 67.5ml/min
   ED_to_OR = 0;
else % else if you run out of WB -> start RBC
    rbc_mlpermin_ED = mlper_rbc / (ED_flowspeed * sectomin);
    EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / rbc_mlpermin_ED);
 
    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %rbc_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end
 
    rbc_rate3B = [ones(1, ED_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    
    % ED_flowtime_afterCarryOver = phaseFour-wb_LastProductIndex - length(rbc_rate3B);
    ED_flowtime_afterCarryOver = phaseFour-wb_LastProductIndex;
    
    rbc_numProd_ED = floor(ED_flowtime_afterCarryOver / length(rbc_rate3B));

    rbc_remaining_ED = rbc_total_transfused - (rbc_numProdPreHosp + NumtransitionProducts);
    if rbc_numProd_ED >= rbc_remaining_ED
        rbc_numProd_ED = rbc_remaining_ED ; % # of blood products max remaining
        rbc_TimeRemainder_ED = 0;
        rbc_rate3C = ones(1, rbc_TimeRemainder_ED);
    elseif rbc_numProd_ED < rbc_remaining_ED
        rbc_numProd_ED = rbc_numProd_ED ; % # of blood products not changed
        rbc_TimeRemainder_ED = ED_flowtime_afterCarryOver - rbc_numProd_ED * length(rbc_rate3B);
        rbc_rate3C = ones(1, rbc_TimeRemainder_ED);  % 540ml / 8min = 67.5ml/min
    end

    %  Calculate Numb. of COMPLETE Products that are given in ED --------
    ED_to_OR = mlper_rbc - rbc_TimeRemainder_ED * rbc_mlpermin_ED;
    % If transfusion perfectly timed with phase transition
    if ED_to_OR == mlper_rbc
        ED_to_OR = 0;
    end

end  % END OF if wb_lastProductIndex > phaseFour
 
% ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
if ~isempty(rbc_rate3C)
    NumtransitionProducts = NumtransitionProducts + 1;
end
 
% ---------
% ---- Third: Define Rate and number of products given in OR -----
% ---------
OR_flowtime = phaseFive - phaseFour;

if wb_LastProductIndex > phaseFive
   rbc_ED_to_OR_RemainingRate = 0;
   rbc_rate4A = ones(1, rbc_ED_to_OR_RemainingRate);  % 540ml / 8min = 67.5ml/min    
   rbc_rate4B=zeros(1, OR_flowtime * sectomin);
   rbc_numProd_OR = 0;
   rbc_TimeRemainder_OR = 0;
   rbc_rate4C = ones(1, rbc_TimeRemainder_OR);  % 540ml / 8min = 67.5ml/min
   ED_to_OR = 0;
else % else if you run out of WB -> start RBC
    mlperminrbc_OR = mlper_rbc / (OR_flowspeed * sectomin);
    ED_to_OR_RemainingRate = ceil(ED_to_OR / mlperminrbc_OR); % Round up for remaining time (ex. 2.2min rounds up to 3 total minutes)
 
    % adjust ED to OR if there are no remaining bags
    if ED_to_OR_RemainingRate==0
        rbc_rate4A = [ones(1, ED_to_OR_RemainingRate * sectomin), zeros(1, ED_to_OR_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        rbc_rate4A = [ones(1, ED_to_OR_RemainingRate), zeros(1, OR_TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end    
    
    rbc_rate4B = [ones(1, OR_flowspeed * sectomin), zeros(1, OR_TimeToChangeBag * sectomin)]; 
    OR_flowtime_afterCarryOver = phaseFive-wb_LastProductIndex - length(rbc_rate4B);
    rbc_numProd_OR = floor(OR_flowtime_afterCarryOver / length(rbc_rate4B));
 
    rbc_Remaining_preOR = rbc_total_transfused - (rbc_numProdPreHosp + rbc_numProd_ED + NumtransitionProducts);
    if rbc_numProd_OR >= rbc_Remaining_preOR
        rbc_numProd_OR = rbc_Remaining_preOR ; % # of blood products max remaining
        TimeRemainder_OR = 0;
        rbc_rate4C = ones(1, TimeRemainder_OR);
    elseif rbc_numProd_OR < rbc_Remaining_preOR
        rbc_numProd_OR = rbc_numProd_OR ; % # of blood products not changed
        TimeRemainder_OR = OR_flowtime_afterCarryOver - rbc_numProd_OR * length(rbc_rate4B);
        rbc_rate4C = ones(1, TimeRemainder_OR);
    end
 
    OR_to_recovery = mlper_rbc - TimeRemainder_OR * mlperminrbc_OR;
 
    % If transfusion perfectly timed with phase transition
    if OR_to_recovery == mlper_rbc
        OR_to_recovery = 0;
    end
 
    % ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
    if ~isempty(rbc_rate4C)
       NumtransitionProducts = NumtransitionProducts + 1;
    end
end % END OF: if wb_LastProductIndexp > phaseFive

 
% ---------
% ---- Step 5: Calculate any remaining blood products and give during recovery phase -----
% ---------

mlperminrbc_Recovery = mlper_rbc / (Recovery_flowspeed * sectomin);

if wb_LastProductIndex > phaseFive
    % Calculate difference from how much longer WB is running during recovery
    OR_to_Recovery_RemainingRate = wb_LastProductIndex - phaseFive;
    % Set a vector of zeros from start of recovery to end of WB
    rbc_rate5A = [zeros(1, OR_to_Recovery_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 8min = 67.5ml/min
    rbc_numProd_Recovery = rbc_total_transfused - (rbc_numProdPreHosp + rbc_numProd_ED + rbc_numProd_OR + NumtransitionProducts);
    if rbc_numProd_Recovery==0
        rbc_rate5B = [ones(1, rbc_numProd_Recovery * sectomin), zeros(1, rbc_numProd_Recovery * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        rbc_rate5B = [ones(1, Recovery_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 6min = 90ml/min
    end
 
    Recovery_flowtime_afterCarryOver = rbc_numProd_Recovery * length(rbc_rate5B);
    TimeRemainder_Recovery = duration - rbc_numProd_Recovery * length(rbc_rate5B);

else
    rbc_numProd_Recovery = rbc_total_transfused - (rbc_numProdPreHosp + rbc_numProd_ED + rbc_numProd_OR + NumtransitionProducts);
    OR_to_Recovery_RemainingRate = ceil(OR_to_recovery / mlperminrbc_Recovery);
 
    % adjust OR to recovery if there are no remaining bags
    if OR_to_Recovery_RemainingRate==0
        rbc_rate5A = [ones(1, OR_to_Recovery_RemainingRate * sectomin), zeros(1, OR_to_Recovery_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        rbc_rate5A = [ones(1, OR_to_Recovery_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 8min = 67.5ml/min
    end
 
    if rbc_numProd_Recovery==0
        rbc_rate5B = [ones(1, rbc_numProd_Recovery * sectomin), zeros(1, rbc_numProd_Recovery * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        rbc_rate5B = [ones(1, Recovery_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 6min = 90ml/min
    end
 
    Recovery_flowtime_afterCarryOver = rbc_numProd_Recovery * length(rbc_rate5B);
    TimeRemainder_Recovery = duration - rbc_numProd_Recovery * length(rbc_rate5B);
 
end % END of: if wb_LastProductIndexp > phaseFive
 
% ---------
% ---- Step 6: Update Pulse Blood Table -----
% ---------
 
% rbc_end = equilibrationB + PreHosp_flowtime ...
%         + length(rbc_rate3A) + (rbc_numProd_ED * length(rbc_rate3B)) + length(rbc_rate3C) ...
%         + length(rbc_rate4A) + (rbc_numProd_OR * length(rbc_rate4B)) + length(rbc_rate4C) ...
%         + length(rbc_rate5A) + (rbc_numProd_Recovery * length(rbc_rate5B)) ;
 
% Create vectors for each rate
vec2A = repmat(rbc_rate2A, 1, rbc_numProdPreHosp);
vec2B = repmat(rbc_rate2B, 1, 1);
vec3A = repmat(rbc_rate3A, 1, 1);
vec3B = repmat(rbc_rate3B, 1, rbc_numProd_ED);
vec3C = repmat(rbc_rate3C, 1, 1);
vec4A = repmat(rbc_rate4A, 1, 1);
vec4B = repmat(rbc_rate4B, 1, rbc_numProd_OR);
vec4C = repmat(rbc_rate4C, 1, 1);
vec5A = repmat(rbc_rate5A, 1, 1);
vec5B = repmat(rbc_rate5B, 1, rbc_numProd_Recovery);
 
% Check which rates are not empty
isEmpty = [isempty(rbc_rate2A), isempty(rbc_rate2B), isempty(rbc_rate3A), isempty(rbc_rate3B), isempty(rbc_rate3C), ...
    isempty(rbc_rate4A), isempty(rbc_rate4B), isempty(rbc_rate4C), ...
    isempty(rbc_rate5A), isempty(rbc_rate5B)];
 
% Create vectors for each rate
if rbc_PreHosp == 1 && number_of_MTPs == 0 
% if rbc_PreHosp == 0 && rbc_total_transfused == 0 
rbc_vecs = {repmat(rbc_rate2A, 1, rbc_numProdPreHosp), repmat(rbc_rate2B, 1, 1) ...
        repmat(rbc_rate3A, 1, 1), repmat(rbc_rate3B, 1, rbc_numProd_ED), repmat(rbc_rate3C, 1, 1), ...
        repmat(rbc_rate4A, 1, 1), repmat(rbc_rate4B, 1, rbc_numProd_OR), repmat(rbc_rate4C, 1, 1), ...
        repmat(rbc_rate5A, 1, 1), repmat(rbc_rate5B, 1, rbc_numProd_Recovery)};
elseif rbc_PreHosp == 0 && number_of_MTPs > 0 
% elseif rbc_numProdPreHosp == 0 && rbc_total_transfused > 0 
rbc_vecs = {repmat(rbc_rate2A, 1, 1), repmat(rbc_rate2B, 1, 1) ...
        repmat(rbc_rate3A, 1, 1), repmat(rbc_rate3B, 1, rbc_numProd_ED), repmat(rbc_rate3C, 1, 1), ...
        repmat(rbc_rate4A, 1, 1), repmat(rbc_rate4B, 1, rbc_numProd_OR), repmat(rbc_rate4C, 1, 1), ...
        repmat(rbc_rate5A, 1, 1), repmat(rbc_rate5B, 1, rbc_numProd_Recovery)};
else
rbc_vecs = {repmat(rbc_rate2A, 1, rbc_numProdPreHosp), repmat(rbc_rate2B, 1, 1) ...
        repmat(rbc_rate3A, 1, 1), repmat(rbc_rate3B, 1, rbc_numProd_ED), repmat(rbc_rate3C, 1, 1), ...
        repmat(rbc_rate4A, 1, 1), repmat(rbc_rate4B, 1, rbc_numProd_OR), repmat(rbc_rate4C, 1, 1), ...
        repmat(rbc_rate5A, 1, 1), repmat(rbc_rate5B, 1, rbc_numProd_Recovery)};
end

% Initialize the temp vector for updating rates
% give_rbc_result=zeros(1,wb_LastProductIndexp);
give_rbc_result=0;
 
% Set the values based on non-empty rates
for i = find(~isEmpty)
    give_rbc_result = [give_rbc_result, rbc_vecs{i}];
end
%  Remove the 0 in give_wb initialization
give_rbc_result = give_rbc_result(2:length(give_rbc_result));

% Add time to EMS arrival to account for the time pt is bleeding without resuscitation
% give_rbc(1:(length(give_rbc_result))) = give_rbc_result ;
if rbc_PreHosp==0
    % PulsebloodStart=start_bleed+Time2EMS_Arrival;
    PulsebloodStart=wb_LastProductIndex;

    give_rbc(PulsebloodStart+1:(PulsebloodStart+length(give_rbc_result))) = give_rbc_result ;
    % give_rbc(Time2EMS_Arrival:(Time2EMS_Arrival+length(give_rbc_result)-1)) = give_rbc_result ;
    % give_rbc(Time2EMS_Arrival+1:(Time2EMS_Arrival+length(give_rbc_result))) = give_rbc_result ;
else
    % give_rbc(1:(1+length(give_rbc_result)-1)) = give_rbc_result ;
    give_rbc(PulsebloodStart+1:(PulsebloodStart+length(give_rbc_result))) = give_rbc_result ;
end

% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give NO RBC and YES plasma before ED phase, NO MTPs
% ------------------------------------------------------------------
% ------------------------------------------------------------------
if rbc_PreHosp==0 && plasma_PreHosp == 1 && number_of_MTPs == 0 

        plasma_rate2A=[ones(1, plasma_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        plasma_mlpermin_EMS = mlper_plasma / (plasma_Prehosp_flowspeed * sectomin);
        plasma_numProdPreHosp = floor(PreHosp_flowtime / length(plasma_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - plasma_numProdPreHosp * length(plasma_rate2A);
        plasma_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   %  Calculate Products that is given as you transition to ED --------
        PreHosp_to_ED = mlper_plasma - TimeRemainder_PreHosp * plasma_mlpermin_EMS;
        plasma_mlpermin_ED = mlper_plasma / (ED_flowspeed * sectomin);
        EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / plasma_mlpermin_ED);
    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %plasma_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end
% Create vectors for each rate
vec2A = repmat(plasma_rate2A, 1, plasma_numProdPreHosp);
vec2B = repmat(plasma_rate2B, 1, 1);
vec3A = repmat(plasma_rate3A, 1, 1);
Plasma_preHosp_vec=[vec2A,vec2B,vec3A];

% Combine vectors based on conditions
give_plasma(phaseOne:(phaseOne+length(Plasma_preHosp_vec)-1)) = Plasma_preHosp_vec ;

% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give RBC and plasma before ED, NO MPTs
% ------------------------------------------------------------------
% ------------------------------------------------------------------
elseif rbc_PreHosp==1 && plasma_PreHosp == 1 && number_of_MTPs==0
give_plasma = give_rbc;

        plasma_rate2A=[ones(1, plasma_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        plasma_mlpermin_EMS = mlper_plasma / (plasma_Prehosp_flowspeed * sectomin);
        plasma_numProdPreHosp = floor(PreHosp_flowtime / length(plasma_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - plasma_numProdPreHosp * length(plasma_rate2A);
        plasma_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   %  Calculate Products that is given as you transition to ED --------
        PreHosp_to_ED = mlper_plasma - TimeRemainder_PreHosp * plasma_mlpermin_EMS;
        plasma_mlpermin_ED = mlper_plasma / (ED_flowspeed * sectomin);
        EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / plasma_mlpermin_ED);
    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %plasma_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end
% Create vectors for each rate
vec2A = repmat(plasma_rate2A, 1, plasma_numProdPreHosp);
vec2B = repmat(plasma_rate2B, 1, 1);
vec3A = repmat(plasma_rate3A, 1, 1);
Plasma_preHosp_vec=[vec2A,vec2B,vec3A];

% Combine vectors based on conditions
give_plasma(phaseOne:(phaseOne+length(Plasma_preHosp_vec)-1)) = Plasma_preHosp_vec ;

% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give RBC, NOT plasma before ED phase, and MTPs in ED
% ------------------------------------------------------------------
% ------------------------------------------------------------------
elseif (rbc_PreHosp==0 && plasma_PreHosp == 0 && number_of_MTPs>0)  || ...
        (rbc_PreHosp==1 && plasma_PreHosp == 0 && number_of_MTPs>0)

% Start giving plasma and rbc prehospital (i.e start at cycle 2)
    MTP_start=phaseThree + length(rbc_rate3A);

    for i=(MTP_start):length(give_MTP)
    % for i=(phaseThree):length(give_MTP)
    % for i=2:length(give_MTP)
        if give_rbc(i-1)==0 && give_rbc(i)==1
            rbc_counter = rbc_counter + 1;
        end

    give_MTP(i)=0;
    
    % if (rbc_counter ~= 0 && rbc_counter ~= number_of_MTPs*rbc_in_MTP )  && mod(rbc_counter,rbc_in_MTP) == 0
    if (rbc_counter ~= 0 && rbc_counter ~= rbc_total_transfused )  && mod(rbc_counter,rbc_in_MTP) ~= 0
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    elseif (rbc_counter == rbc_total_transfused && give_rbc(i)~=0 )  && mod(rbc_counter,rbc_in_MTP) == 0
        give_MTP(i)=1;
    end

    if give_rbc(i)==1 && (rbc_counter/rbc_in_MTP == 1 || rbc_counter/rbc_in_MTP == 2 || rbc_counter/rbc_in_MTP == 3) && (rbc_counter ~= rbc_total_transfused)
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    end

    if give_MTP(i)==1
    % if give_MTP(i)==1 && mod(plasma_counter,plasma_in_MTP) == 1
       give_plasma(i) = give_rbc(i) ;
       if give_plasma(i-1)==0 && give_plasma(i)==1
           plasma_counter = plasma_counter +1;
       end
       if give_MTP(i) > give_MTP(i-1)
           plasma_counter = 0 ;
       end
       if plasma_counter >= plasma_in_MTP
           give_plasma(i)=0;
       end

    end % end of give_MTP(i)==1

    % Give a unit of platelets for each MTP ------- 
    give_platelet(i) = give_rbc(i) ;
    if give_platelet(i-1)==0 && give_platelet(i)==1
        platelet_counter = platelet_counter +1;
    end
    if give_MTP(i) > give_MTP(i-1)
        platelet_counter = 0 ;
    end
    if platelet_counter >= platlets_in_MTP
        give_platelet(i)=0;
    end

    % if give_rbc(i) < give_rbc(i-1) && give_rbc(i-3) ==0
    %     give_MTP(i)=0;
    % end

end


% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give RBC, AND plasma before ED phase, AND MTPs in ED
% ------------------------------------------------------------------
% ------------------------------------------------------------------
elseif (rbc_PreHosp==0 && plasma_PreHosp == 1 && number_of_MTPs>0) || ...
    (rbc_PreHosp==1 && plasma_PreHosp == 1 && number_of_MTPs>0)

        plasma_rate2A=[ones(1, plasma_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        plasma_mlpermin_EMS = mlper_plasma / (plasma_Prehosp_flowspeed * sectomin);
        plasma_numProdPreHosp = floor(PreHosp_flowtime / length(plasma_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - plasma_numProdPreHosp * length(plasma_rate2A);
        plasma_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   %  Calculate Products that is given as you transition to ED --------
        PreHosp_to_ED = mlper_plasma - TimeRemainder_PreHosp * plasma_mlpermin_EMS;
        plasma_mlpermin_ED = mlper_plasma / (ED_flowspeed * sectomin);
        EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / plasma_mlpermin_ED);
    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %plasma_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end
% Create vectors for each rate
vec2A = repmat(plasma_rate2A, 1, plasma_numProdPreHosp);
vec2B = repmat(plasma_rate2B, 1, 1);
vec3A = repmat(plasma_rate3A, 1, 1);
Plasma_preHosp_vec=[vec2A,vec2B,vec3A];

% Combine vectors based on conditions
give_plasma(phaseOne:(phaseOne+length(Plasma_preHosp_vec)-1)) = Plasma_preHosp_vec ;


% Start giving plasma and rbc prehospital (i.e start at cycle 2)
    MTP_start=phaseThree + length(rbc_rate3A);

    for i=(MTP_start):length(give_MTP)
    % for i=(phaseThree):length(give_MTP)
    % for i=2:length(give_MTP)
        if give_rbc(i-1)==0 && give_rbc(i)==1
            rbc_counter = rbc_counter + 1;
        end

    give_MTP(i)=0;
    
    % if (rbc_counter ~= 0 && rbc_counter ~= number_of_MTPs*rbc_in_MTP )  && mod(rbc_counter,rbc_in_MTP) == 0
    if (rbc_counter ~= 0 && rbc_counter ~= rbc_total_transfused )  && mod(rbc_counter,rbc_in_MTP) ~= 0
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    elseif (rbc_counter == rbc_total_transfused && give_rbc(i)~=0 )  && mod(rbc_counter,rbc_in_MTP) == 0
        give_MTP(i)=1;
    end

    if give_rbc(i)==1 && (rbc_counter/rbc_in_MTP == 1 || rbc_counter/rbc_in_MTP == 2 || rbc_counter/rbc_in_MTP == 3) && (rbc_counter ~= rbc_total_transfused)
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    end

    if give_MTP(i)==1
    % if give_MTP(i)==1 && mod(plasma_counter,plasma_in_MTP) == 1
       give_plasma(i) = give_rbc(i) ;
       if give_plasma(i-1)==0 && give_plasma(i)==1
           plasma_counter = plasma_counter +1;
       end
       if give_MTP(i) > give_MTP(i-1)
           plasma_counter = 0 ;
       end
       if plasma_counter >= plasma_in_MTP
           give_plasma(i)=0;
       end

    end % end of give_MTP(i)==1

    % Give a unit of platelets for each MTP ------- 
    give_platelet(i) = give_rbc(i) ;
    if give_platelet(i-1)==0 && give_platelet(i)==1
        platelet_counter = platelet_counter +1;
    end
    if give_MTP(i) > give_MTP(i-1)
        platelet_counter = 0 ;
    end
    if platelet_counter >= platlets_in_MTP
        give_platelet(i)=0;
    end

    end

end

% ----------------------------------------
% (Start path B plasma > RBC in MTP)
% ----------------------------------------
else % MIDDLE OF Section 2 
% ----------------------------------------
% (Start path B plasma > RBC in MTP)
% ----------------------------------------

% -------------------------------------------------------
% ------- Define number RBC_pulse_Table -----------------
% -------------------------------------------------------
give_plasma = zeros(duration,1);
 
% Initialize rate of RBC
plasma_rate1 = 0; % Rate during phaseOne-Two (preEMS)
plasma_rate2 = 0; % Rate during phaseTwo-Three (EMS)
plasma_rate3A = 0; % Rate during phaseThree-Four (ED)
plasma_rate3B = 0; % Rate during phaseThree-Four (ED)
plasma_rate3C = 0; % Rate during phaseThree-Four (ED)
plasma_rate4A = 0;  % Rate during phase Four-Five (OR)
plasma_rate4B = 0;  % Rate during phase Four-Five (OR)
plasma_rate4C = 0;  % Rate during phase Four-Five (OR)
plasma_rate5A = 0;  % Rate during phase Recovery
plasma_rate5B = 0;  % Rate during phase Recovery
 
NumtransitionProducts = 0;
  
% ---------
% ---- Step 1A: Define Rate and number of products given PreEMS (Rate1) -----
% ---------
 
plasma_rate1 = 0; % Rate during phaseOne-Two (preEMS)
 
% ---------
% ---- Step 1B: Define Rate and number of products given Prehospital -----
% ---------
 
PreHosp_flowtime = phaseThree - phaseTwo;

if wb_LastProductIndex > phaseThree
   plasma_mlpermin_EMS = mlper_plasma / (plasma_Prehosp_flowspeed * sectomin);
   plasma_numProdPreHosp = 0;
   TimeRemainder_PreHosp = 0;
   plasma_rate2A=zeros(1, plasma_numProdPreHosp * plasma_Prehosp_flowspeed * sectomin);
   plasma_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   PreHosp_to_ED = 0;
else 
   if plasma_PreHosp == 0
        plasma_rate2A=zeros(1, plasma_Prehosp_flowspeed * sectomin);
        plasma_mlpermin_EMS = mlper_plasma / (plasma_Prehosp_flowspeed * sectomin);
        plasma_numProdPreHosp = 0;
        TimeRemainder_PreHosp = 0;
        plasma_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
        PreHosp_to_ED = 0;   
   else
        plasma_rate2A=[ones(1, plasma_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        plasma_mlpermin_EMS = mlper_plasma / (plasma_Prehosp_flowspeed * sectomin);
        plasma_numProdPreHosp = floor(PreHosp_flowtime / length(plasma_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - plasma_numProdPreHosp * length(plasma_rate2A);
        plasma_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
   %  Calculate Products that is given as you transition to ED --------
        PreHosp_to_ED = mlper_plasma - TimeRemainder_PreHosp * plasma_mlpermin_EMS;
   end
end

% ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
if ~isempty(plasma_rate2B) % numel = number of array elements
    NumtransitionProducts = NumtransitionProducts + 1;
end
 
% ---------
% ---- Second: Define Rate and number of products given in ED -----
% ---------

ED_flowtime = phaseFour - phaseThree;

ED_counter=1;


if wb_LastProductIndex > phaseFour
   plasma_EMS_to_ED_RemainingRate = 0;
   plasma_rate3A = ones(1, plasma_EMS_to_ED_RemainingRate);  % 540ml / 8min = 67.5ml/min    
   plasma_rate3B=zeros(1, ED_flowtime * sectomin);
   plasma_numProd_ED = 0;
   plasma_TimeRemainder_ED = 0;
   plasma_rate3C = ones(1, plasma_TimeRemainder_ED);  % 540ml / 8min = 67.5ml/min
   ED_to_OR = 0;
else % else if you run out of WB -> start plasma
    plasma_mlpermin_ED = mlper_plasma / (ED_flowspeed * sectomin);
    EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / plasma_mlpermin_ED);
 
    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %plasma_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        plasma_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end
 
    plasma_rate3B = [ones(1, ED_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    ED_flowtime_afterCarryOver = phaseFour-wb_LastProductIndex - length(plasma_rate3B);
    %  Calculate Numb. of COMPLETE Products that are given in ED --------
    plasma_numProd_ED = floor(ED_flowtime_afterCarryOver / length(plasma_rate3B));

    plasma_remaining_ED = plasma_total_transfused - (plasma_numProdPreHosp + NumtransitionProducts);

    plasma_TimeRemainder_ED = ED_flowtime_afterCarryOver - plasma_numProd_ED * length(plasma_rate3B);
    if plasma_numProd_ED >= plasma_remaining_ED
        plasma_numProd_ED = plasma_remaining_ED ; % # of blood products max remaining
        plasma_TimeRemainder_ED = 0;
        plasma_rate3C = ones(1, plasma_TimeRemainder_ED);
    elseif plasma_numProd_ED < plasma_remaining_ED
        plasma_numProd_ED = plasma_numProd_ED ; % # of blood products not changed
        plasma_TimeRemainder_ED = ED_flowtime_afterCarryOver - plasma_numProd_ED * length(plasma_rate3B);
        plasma_rate3C = ones(1, plasma_TimeRemainder_ED);  % 540ml / 8min = 67.5ml/min
    end
    
    ED_to_OR = mlper_plasma - plasma_TimeRemainder_ED * plasma_mlpermin_ED;    
    % If transfusion perfectly timed with phase transition
    if ED_to_OR == mlper_plasma
        ED_to_OR = 0;
    end


end  % END OF if wb_lastProductIndex > phaseFour
 
% ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
if ~isempty(plasma_rate3C)
    NumtransitionProducts = NumtransitionProducts + 1;
end
 
% ---------
% ---- Third: Define Rate and number of products given in OR -----
% ---------
OR_flowtime = phaseFive - phaseFour;

if wb_LastProductIndex > phaseFive
   plasma_ED_to_OR_RemainingRate = 0;
   plasma_rate4A = ones(1, plasma_ED_to_OR_RemainingRate);  % 540ml / 8min = 67.5ml/min    
   plasma_rate4B=zeros(1, OR_flowtime * sectomin);
   plasma_numProd_OR = 0;
   plasma_TimeRemainder_OR = 0;
   plasma_rate4C = ones(1, plasma_TimeRemainder_OR);  % 540ml / 8min = 67.5ml/min
   ED_to_OR = 0;
else % else if you run out of WB -> start plasma
    mlperminplasma_OR = mlper_plasma / (OR_flowspeed * sectomin);
    ED_to_OR_RemainingRate = ceil(ED_to_OR / mlperminplasma_OR); % Round up for remaining time (ex. 2.2min rounds up to 3 total minutes)
 
    % adjust ED to OR if there are no remaining bags
    if ED_to_OR_RemainingRate==0
        plasma_rate4A = [ones(1, ED_to_OR_RemainingRate * sectomin), zeros(1, ED_to_OR_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        plasma_rate4A = [ones(1, ED_to_OR_RemainingRate), zeros(1, OR_TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end    
    
    plasma_rate4B = [ones(1, OR_flowspeed * sectomin), zeros(1, OR_TimeToChangeBag * sectomin)]; 
    OR_flowtime_afterCarryOver = phaseFive-wb_LastProductIndex - length(plasma_rate4B);
    plasma_numProd_OR = floor(OR_flowtime_afterCarryOver / length(plasma_rate4B));
 
    plasma_Remaining_preOR = plasma_total_transfused - (plasma_numProdPreHosp + plasma_numProd_ED + NumtransitionProducts);
    if plasma_numProd_OR >= plasma_Remaining_preOR
        plasma_numProd_OR = plasma_Remaining_preOR ; % # of blood products max remaining
        TimeRemainder_OR = 0;
        plasma_rate4C = ones(1, TimeRemainder_OR);
    elseif plasma_numProd_OR < plasma_Remaining_preOR
        plasma_numProd_OR = plasma_numProd_OR ; % # of blood products not changed
        TimeRemainder_OR = OR_flowtime_afterCarryOver - plasma_numProd_OR * length(plasma_rate4B);
        plasma_rate4C = ones(1, TimeRemainder_OR);
    end
 
    OR_to_recovery = mlper_plasma - TimeRemainder_OR * mlperminplasma_OR;
 
    % If transfusion perfectly timed with phase transition
    if OR_to_recovery == mlper_plasma
        OR_to_recovery = 0;
    end
 
    % ---- Calculate the number of products that are given between phases (ex. while going from ED to OR) -----
    if ~isempty(plasma_rate4C)
       NumtransitionProducts = NumtransitionProducts + 1;
    end
end % END OF: if wb_LastProductIndexp > phaseFive

 
% ---------
% ---- Step 5: Calculate any remaining blood products and give during recovery phase -----
% ---------

mlperminplasma_Recovery = mlper_plasma / (Recovery_flowspeed * sectomin);

if wb_LastProductIndex > phaseFive
    % Calculate difference from how much longer WB is running during recovery
    OR_to_Recovery_RemainingRate = wb_LastProductIndex - phaseFive;
    % Set a vector of zeros from start of recovery to end of WB
    plasma_rate5A = [zeros(1, OR_to_Recovery_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 8min = 67.5ml/min
    plasma_numProd_Recovery = plasma_total_transfused - (plasma_numProdPreHosp + plasma_numProd_ED + plasma_numProd_OR + NumtransitionProducts);
    if plasma_numProd_Recovery==0
        plasma_rate5B = [ones(1, plasma_numProd_Recovery * sectomin), zeros(1, plasma_numProd_Recovery * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        plasma_rate5B = [ones(1, Recovery_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 6min = 90ml/min
    end
 
    Recovery_flowtime_afterCarryOver = plasma_numProd_Recovery * length(plasma_rate5B);
    TimeRemainder_Recovery = duration - plasma_numProd_Recovery * length(plasma_rate5B);

else
    plasma_numProd_Recovery = plasma_total_transfused - (plasma_numProdPreHosp + plasma_numProd_ED + plasma_numProd_OR + NumtransitionProducts);
    OR_to_Recovery_RemainingRate = ceil(OR_to_recovery / mlperminplasma_Recovery);
 
    % adjust OR to recovery if there are no remaining bags
    if OR_to_Recovery_RemainingRate==0
        plasma_rate5A = [ones(1, OR_to_Recovery_RemainingRate * sectomin), zeros(1, OR_to_Recovery_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        plasma_rate5A = [ones(1, OR_to_Recovery_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 8min = 67.5ml/min
    end
 
    if plasma_numProd_Recovery==0
        plasma_rate5B = [ones(1, plasma_numProd_Recovery * sectomin), zeros(1, plasma_numProd_Recovery * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    else
        plasma_rate5B = [ones(1, Recovery_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];  % 540ml / 6min = 90ml/min
    end
 
    Recovery_flowtime_afterCarryOver = plasma_numProd_Recovery * length(plasma_rate5B);
    TimeRemainder_Recovery = duration - plasma_numProd_Recovery * length(plasma_rate5B);
 
end % END of: if wb_LastProductIndexp > phaseFive
 
% ---------
% ---- Step 6: Update Pulse Blood Table -----
% ---------
 
% plasma_end = equilibrationB + PreHosp_flowtime ...
%         + length(plasma_rate3A) + (plasma_numProd_ED * length(plasma_rate3B)) + length(plasma_rate3C) ...
%         + length(plasma_rate4A) + (plasma_numProd_OR * length(plasma_rate4B)) + length(plasma_rate4C) ...
%         + length(plasma_rate5A) + (plasma_numProd_Recovery * length(plasma_rate5B)) ;
 
% Create vectors for each rate
vec2A = repmat(plasma_rate2A, 1, plasma_numProdPreHosp);
vec2B = repmat(plasma_rate2B, 1, 1);
vec3A = repmat(plasma_rate3A, 1, 1);
vec3B = repmat(plasma_rate3B, 1, plasma_numProd_ED);
vec3C = repmat(plasma_rate3C, 1, 1);
vec4A = repmat(plasma_rate4A, 1, 1);
vec4B = repmat(plasma_rate4B, 1, plasma_numProd_OR);
vec4C = repmat(plasma_rate4C, 1, 1);
vec5A = repmat(plasma_rate5A, 1, 1);
vec5B = repmat(plasma_rate5B, 1, plasma_numProd_Recovery);
 
% Check which rates are not empty
isEmpty = [isempty(plasma_rate2A), isempty(plasma_rate2B), isempty(plasma_rate3A), isempty(plasma_rate3B), isempty(plasma_rate3C), ...
    isempty(plasma_rate4A), isempty(plasma_rate4B), isempty(plasma_rate4C), ...
    isempty(plasma_rate5A), isempty(plasma_rate5B)];
 
% Create vectors for each rate
plasma_vecs = {repmat(plasma_rate2A, 1, plasma_numProdPreHosp), repmat(plasma_rate2B, 1, 1) ...
        repmat(plasma_rate3A, 1, 1), repmat(plasma_rate3B, 1, plasma_numProd_ED), repmat(plasma_rate3C, 1, 1), ...
        repmat(plasma_rate4A, 1, 1), repmat(plasma_rate4B, 1, plasma_numProd_OR), repmat(plasma_rate4C, 1, 1), ...
        repmat(plasma_rate5A, 1, 1), repmat(plasma_rate5B, 1, plasma_numProd_Recovery)};
 
% Create vectors for each rate
if plasma_PreHosp == 1 && number_of_MTPs == 0 
plasma_vecs = {repmat(plasma_rate2A, 1, plasma_numProdPreHosp), repmat(plasma_rate2B, 1, 1) ...
        repmat(plasma_rate3A, 1, 1), repmat(plasma_rate3B, 1, plasma_numProd_ED), repmat(plasma_rate3C, 1, 1), ...
        repmat(plasma_rate4A, 1, 1), repmat(plasma_rate4B, 1, plasma_numProd_OR), repmat(plasma_rate4C, 1, 1), ...
        repmat(plasma_rate5A, 1, 1), repmat(plasma_rate5B, 1, plasma_numProd_Recovery)};
elseif plasma_PreHosp == 0 && number_of_MTPs > 0 
plasma_vecs = {repmat(plasma_rate2A, 1, 1), repmat(plasma_rate2B, 1, 1) ...
        repmat(plasma_rate3A, 1, 1), repmat(plasma_rate3B, 1, plasma_numProd_ED), repmat(plasma_rate3C, 1, 1), ...
        repmat(plasma_rate4A, 1, 1), repmat(plasma_rate4B, 1, plasma_numProd_OR), repmat(plasma_rate4C, 1, 1), ...
        repmat(plasma_rate5A, 1, 1), repmat(plasma_rate5B, 1, plasma_numProd_Recovery)};
else
plasma_vecs = {repmat(plasma_rate2A, 1, plasma_numProdPreHosp), repmat(plasma_rate2B, 1, 1) ...
        repmat(plasma_rate3A, 1, 1), repmat(plasma_rate3B, 1, plasma_numProd_ED), repmat(plasma_rate3C, 1, 1), ...
        repmat(plasma_rate4A, 1, 1), repmat(plasma_rate4B, 1, plasma_numProd_OR), repmat(plasma_rate4C, 1, 1), ...
        repmat(plasma_rate5A, 1, 1), repmat(plasma_rate5B, 1, plasma_numProd_Recovery)};
end

% Initialize the temp vector for updating rates
% give_plasma_result=zeros(1,wb_LastProductIndex);
give_plasma_result=0;
 
% Set the values based on non-empty rates
for i = find(~isEmpty)
    give_plasma_result = [give_plasma_result, plasma_vecs{i}];
end
%  Remove the 0 in give_wb initialization
give_plasma_result = give_plasma_result(2:length(give_plasma_result));

% Combine vectors based on conditions
% give_plasma(Time2EMS_Arrival:(Time2EMS_Arrival+length(give_plasma_result)-1)) = give_plasma_result ;

if plasma_PreHosp==0
    PulsebloodStart=wb_LastProductIndex;
    Interval = PulsebloodStart+1:(PulsebloodStart+length(give_plasma_result));
    % give_plasma(Time2EMS_Arrival:(Time2EMS_Arrival+length(give_plasma_result)-1)) = give_plasma_result ;
    give_plasma(Interval) = give_plasma_result ;
else
    give_plasma(1:(1+length(give_plasma_result)-1)) = give_plasma_result ;
end

% Add time to EMS arrival to account for the time pt is bleeding without resuscitation
% give_rbc(1:(length(give_rbc_result))) = give_rbc_result ;
% if plasma_PreHosp==0
%     PulsebloodStart=start_bleed+Time2EMS_Arrival;
%     give_plasma(PulsebloodStart+1:(PulsebloodStart+length(give_rbc_result))) = give_plasma_result ;
% else
%     give_plasma(PulsebloodStart+1:(PulsebloodStart+length(give_rbc_result))) = give_plasma_result ;
% end



% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give NO RBC and YES plasma before ED phase, NO MTPs
% ------------------------------------------------------------------
% ------------------------------------------------------------------
if rbc_PreHosp==1 && plasma_PreHosp==0 && number_of_MTPs == 0 

        rbc_rate2A=[ones(1, rbc_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
        rbc_numProdPreHosp = floor(PreHosp_flowtime / length(rbc_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - rbc_numProdPreHosp * length(rbc_rate2A);
        rbc_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
        PreHosp_to_ED = mlper_rbc - TimeRemainder_PreHosp * rbc_mlpermin_EMS;
   %  Calculate Products that is given as you transition to ED --------
        rbc_mlpermin_ED = mlper_rbc / (ED_flowspeed * sectomin);
    EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / rbc_mlpermin_ED);

    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %rbc_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end


% Create vectors for each rate
vec2A = repmat(rbc_rate2A, 1, rbc_numProdPreHosp);
vec2B = repmat(rbc_rate2B, 1, 1);
vec3A = repmat(rbc_rate3A, 1, 1);
RBC_preHosp_vec=[vec2A,vec2B,vec3A];

% Combine vectors based on conditions
give_rbc(phaseOne:(phaseOne+length(RBC_preHosp_vec)-1)) = RBC_preHosp_vec ;

% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give RBC and plasma before ED, NO MPTs
% ------------------------------------------------------------------
% ------------------------------------------------------------------
elseif rbc_PreHosp==1 && plasma_PreHosp == 1 && number_of_MTPs==0

       rbc_rate2A=[ones(1, rbc_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
        rbc_numProdPreHosp = floor(PreHosp_flowtime / length(rbc_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - rbc_numProdPreHosp * length(rbc_rate2A);
        rbc_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
        PreHosp_to_ED = mlper_rbc - TimeRemainder_PreHosp * rbc_mlpermin_EMS;
   %  Calculate Products that is given as you transition to ED --------
        rbc_mlpermin_ED = mlper_rbc / (ED_flowspeed * sectomin);
    EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / rbc_mlpermin_ED);

    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %rbc_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end


% Create vectors for each rate
vec2A = repmat(rbc_rate2A, 1, rbc_numProdPreHosp);
vec2B = repmat(rbc_rate2B, 1, 1);
vec3A = repmat(rbc_rate3A, 1, 1);
RBC_preHosp_vec=[vec2A,vec2B,vec3A];

% Combine vectors based on conditions
give_rbc(phaseOne:(phaseOne+length(RBC_preHosp_vec)-1)) = RBC_preHosp_vec ;


% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give RBC, NOT plasma before ED phase, and MTPs in ED
% ------------------------------------------------------------------
% ------------------------------------------------------------------
elseif (rbc_PreHosp==0 && plasma_PreHosp == 0 && number_of_MTPs>0)  || ...
        (rbc_PreHosp==0 && plasma_PreHosp == 1 && number_of_MTPs>0)

% Start giving plasma and rbc prehospital (i.e start at cycle 2)
    MTP_start=phaseThree + length(plasma_rate3A);

for i=MTP_start:length(give_MTP)
    if give_plasma(i-1)==0 && give_plasma(i)==1
        plasma_counter = plasma_counter + 1;
    end
    give_MTP(i)=0;
    % if (plasma_counter ~= 0 && plasma_counter ~= number_of_MTPs*plasma_in_MTP )  && mod(plasma_counter,plasma_in_MTP) == 0
    if (plasma_counter ~= 0 && plasma_counter ~= plasma_total_transfused )  && mod(plasma_counter,plasma_in_MTP) ~= 0
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    elseif (plasma_counter == plasma_total_transfused && give_plasma(i)~=0 )  && mod(plasma_counter,plasma_in_MTP) == 0
        give_MTP(i)=1;
    end

    if give_plasma(i)==1 && (plasma_counter/plasma_in_MTP == 1 || plasma_counter/plasma_in_MTP == 2 || plasma_counter/plasma_in_MTP == 3) && (plasma_counter ~= plasma_total_transfused)
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    end

    if give_MTP(i)==1
    % if give_MTP(i)==1 && mod(plasma_counter,plasma_in_MTP) == 1
       give_rbc(i) = give_plasma(i) ;
       if give_rbc(i-1)==0 && give_rbc(i)==1
           rbc_counter = rbc_counter +1;
       end
       if give_MTP(i) > give_MTP(i-1)
           rbc_counter = 0 ;
       end
       if rbc_counter >= rbc_in_MTP
           give_rbc(i)=0;
       end

    % Give a unit of platelets for each MTP ------- 
    give_platelet(i) = give_plasma(i) ;
    if give_platelet(i-1)==0 && give_platelet(i)==1
        platelet_counter = platelet_counter +1;
    end
    if give_MTP(i) > give_MTP(i-1)
        platelet_counter = 0 ;
    end
    if platelet_counter >= platlets_in_MTP
        give_platelet(i)=0;
    end

    end % end of give_MTP(i)==1

end    


% ------------------------------------------------------------------
% ------------------------------------------------------------------
% If you give RBC, AND plasma before ED phase, AND MTPs in ED
% ------------------------------------------------------------------
% ------------------------------------------------------------------
elseif (rbc_PreHosp==1 && plasma_PreHosp == 0 && number_of_MTPs>0) || ...
    (rbc_PreHosp==1 && plasma_PreHosp == 1 && number_of_MTPs>0)

       rbc_rate2A=[ones(1, rbc_Prehosp_flowspeed * sectomin), zeros(1, TimeToChangeBag * sectomin)];
        rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
        rbc_numProdPreHosp = floor(PreHosp_flowtime / length(rbc_rate2A));
        TimeRemainder_PreHosp = PreHosp_flowtime - rbc_numProdPreHosp * length(rbc_rate2A);
        rbc_rate2B = ones(1, TimeRemainder_PreHosp);  % 540ml / 8min = 67.5ml/min
        PreHosp_to_ED = mlper_rbc - TimeRemainder_PreHosp * rbc_mlpermin_EMS;
   %  Calculate Products that is given as you transition to ED --------
        rbc_mlpermin_ED = mlper_rbc / (ED_flowspeed * sectomin);
    EMS_to_ED_RemainingRate = ceil(PreHosp_to_ED / rbc_mlpermin_ED);

    % adjust ems to ED if there are no remaining bags
    if EMS_to_ED_RemainingRate==0
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate * sectomin), zeros(1, EMS_to_ED_RemainingRate * sectomin)];  % blood given at 378ml / 6min = 63ml/min
        %rbc_rate3A = 0;  % blood given at 378ml / 6min = 63ml/min
    else 
        rbc_rate3A = [ones(1, EMS_to_ED_RemainingRate), zeros(1, TimeToChangeBag * sectomin)];  % blood given at 378ml / 6min = 63ml/min
    end

% Create vectors for each rate
vec2A = repmat(rbc_rate2A, 1, rbc_numProdPreHosp);
vec2B = repmat(rbc_rate2B, 1, 1);
vec3A = repmat(rbc_rate3A, 1, 1);
RBC_preHosp_vec=[vec2A,vec2B,vec3A];

% Combine vectors based on conditions
give_rbc(phaseOne:(phaseOne+length(RBC_preHosp_vec)-1)) = RBC_preHosp_vec ;

% Start giving plasma and rbc prehospital (i.e start at cycle 2)
    MTP_start=phaseThree + length(rbc_rate3A);

for i=MTP_start:length(give_MTP)
    if give_plasma(i-1)==0 && give_plasma(i)==1
        plasma_counter = plasma_counter + 1;
    end
    give_MTP(i)=0;
    % if (plasma_counter ~= 0 && plasma_counter ~= number_of_MTPs*plasma_in_MTP )  && mod(plasma_counter,plasma_in_MTP) == 0
    if (plasma_counter ~= 0 && plasma_counter ~= plasma_total_transfused )  && mod(plasma_counter,plasma_in_MTP) ~= 0
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    elseif (plasma_counter == plasma_total_transfused && give_plasma(i)~=0 )  && mod(plasma_counter,plasma_in_MTP) == 0
        give_MTP(i)=1;
    end

    if give_plasma(i)==1 && (plasma_counter/plasma_in_MTP == 1 || plasma_counter/plasma_in_MTP == 2 || plasma_counter/plasma_in_MTP == 3) && (plasma_counter ~= plasma_total_transfused)
        MTP_counter = MTP_counter + 1;
        give_MTP(i)=1;
    end

    if give_MTP(i)==1
    % if give_MTP(i)==1 && mod(plasma_counter,plasma_in_MTP) == 1
       give_rbc(i) = give_plasma(i) ;
       if give_rbc(i-1)==0 && give_rbc(i)==1
           rbc_counter = rbc_counter +1;
       end
       if give_MTP(i) > give_MTP(i-1)
           rbc_counter = 0 ;
       end
       if rbc_counter >= rbc_in_MTP
           give_rbc(i)=0;
       end

    % Give a unit of platelets for each MTP ------- 
    give_platelet(i) = give_plasma(i) ;
    if give_platelet(i-1)==0 && give_platelet(i)==1
        platelet_counter = platelet_counter +1;
    end
    if give_MTP(i) > give_MTP(i-1)
        platelet_counter = 0 ;
    end
    if platelet_counter >= platlets_in_MTP
        give_platelet(i)=0;
    end

    end % end of give_MTP(i)==1

end    

end













end % END OF Section 2 (if RBC > plasma in MTP)







% end % END OF: if WB_total_transfused == 0 || rbc_total_transfused == 0


 
% -------------------------------------------------
% -------------------------------------------------
% Define pulse_blood_expanded table w/ each rbc/pasma/platelet/wb -------------------
% -------------------------------------------------
% -------------------------------------------------
% ResusWB.pulse_blood_expanded(1:duration,1) = give_rbc ;
% ResusWB.pulse_blood_expanded(1:duration,2) = give_plasma ;
% ResusWB.pulse_blood_expanded(1:duration,3) = give_platelet ;
% ResusWB.pulse_blood_expanded(1:duration,4) = give_wb ;

if length(give_rbc) > length(pulse_blood_expanded(1:duration,1)) || length(give_plasma) > length(pulse_blood_expanded(1:duration,2)) || length(give_platelet) > length(pulse_blood_expanded(1:duration,3)) | length(give_wb) > length(pulse_blood_expanded(1:duration,4))
    "Too many blood products have been selected"
    resultString = ['Blood Products given up until time: ', num2str(duration)]
    pulse_blood_expanded(1:duration,1) = give_rbc(1:duration) ;
    pulse_blood_expanded(1:duration,2) = give_plasma(1:duration) ;
    pulse_blood_expanded(1:duration,3) = give_platelet(1:duration) ;
    pulse_blood_expanded(1:duration,4) = give_wb(1:duration) ;
else
    pulse_blood_expanded(1:duration,1) = give_rbc ;
    pulse_blood_expanded(1:duration,2) = give_plasma ;
    pulse_blood_expanded(1:duration,3) = give_platelet ;
    pulse_blood_expanded(1:duration,4) = give_wb ;
end

% Count number of MTPs given
MTP_number=0;
for i=1:duration
    if give_MTP(i)==1 && give_MTP(i-1)==0
        MTP_number=MTP_number+1;
    end
end


ResusCustom.pulse_blood_expanded = pulse_blood_expanded ;
% 
% ResusCustom.pulse_blood_expanded(1:duration,1) = pulse_blood_expanded(1:duration,1) ;
% ResusCustom.pulse_blood_expanded(1:duration,2) = pulse_blood_expanded(1:duration,2) ;
% ResusCustom.pulse_blood_expanded(1:duration,3) = pulse_blood_expanded(1:duration,3) ;
% ResusCustom.pulse_blood_expanded(1:duration,4) = pulse_blood_expanded(1:duration,4) ;

ResusCustom.give_MTP = give_MTP;

end % END OF FUNCTION


% % 
% % % -------------------------------------------------------------------------
% % % Uncheck the following function to double check pulseblood table is
% % % correctly defined -----
% % % -------------------------------------------------------------------------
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
% % % -------------------------------------------------------------------------
% % % -------------------------------------------------------------------------