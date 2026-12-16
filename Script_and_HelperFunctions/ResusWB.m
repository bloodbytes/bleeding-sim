function ResusWB =  ResusWB(...
    equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
    phaseFourB, phaseFive, phaseSix, duration, sectomin, ...
    wb_numProdPreHosp, rbc_PreHosp, plasma_PreHosp, ... % 0 or 1 -> 1 if WB given by EMS
    WB_total_transfused, ...
    number_of_MTPs, rbc_in_MTP, plasma_in_MTP, platlets_in_MTP, ...
    mlper_rbc, mlper_plasma, mlper_plt, ...
    WB_Prehosp_flowspeed, RBCPlasma_Prehosp_flowspeed, ...
    ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag ...
    )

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
if wb_Remaining_Products == 0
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

wb_LastProductIndexp = start_bleed+Time2EMS_Arrival+length(wb_LastProductIndex_tmp);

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
wb_Remaining_Products = WB_total_transfused - (wb_numProdPreHosp + wb_numProd_ED + + wb_numProd_OR + NumtransitionProducts);
if wb_Remaining_Products == 0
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
wb_LastProductIndexp = start_bleed+Time2EMS_Arrival+length(wb_LastProductIndex_tmp);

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



%% Define pulse_blood_expanded table w/ each rbc/pasma/platelet/wb -------------------

pulse_blood_expanded(1:duration,1) = give_rbc ;
pulse_blood_expanded(1:duration,2) = give_plasma ;
pulse_blood_expanded(1:duration,3) = give_platelet ;
pulse_blood_expanded(1:duration,4) = give_wb ;

ResusWB.pulse_blood_expanded(1:duration,1) = pulse_blood_expanded(1:duration,1) ;
ResusWB.pulse_blood_expanded(1:duration,2) = pulse_blood_expanded(1:duration,2) ;
ResusWB.pulse_blood_expanded(1:duration,3) = pulse_blood_expanded(1:duration,3) ;
ResusWB.pulse_blood_expanded(1:duration,4) = pulse_blood_expanded(1:duration,4) ;

% End of defined pulse_blood_expanded table -------------------------------

end
