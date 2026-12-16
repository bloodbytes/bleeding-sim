function ResusGDT =  ResusGDT_noprehospital(equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
    phaseFourB, phaseFive, phaseSix, ...
    wb_numProdPreHosp, rbc_PreHosp, plasma_PreHosp, ...
    WB_total_transfused, GDT_WB_CCT, ...
    number_of_MTPs, rbc_in_MTP, plasma_in_MTP, platlets_in_MTP, ...
    mlperWB, mlper_rbc, mlper_plasma, mlper_plt, ...
    WB_Prehosp_flowspeed, RBCPlasma_Prehosp_flowspeed, ...
    ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag, ...
    duration, sectomin)

%% Define pulse_blood_expanded table ---------------------------------
% In this section I define the times at which blood products are given
% pulse_blood_expanded is a table of 0s and 1s for when blood product is
% given

% -------------------------------------------------------
% This is pulse_blood_table for:
% User defined pulse blood table
% -------------------------------------------------------
% RBCPlasma_Prehosp_flowspeed=12;

plasma_Prehosp_flowspeed = RBCPlasma_Prehosp_flowspeed ;
rbc_Prehosp_flowspeed = RBCPlasma_Prehosp_flowspeed;

% ---------------------------------------------
% ---------------------------------------------
% commment out below if troubleshooting: ---------
% ---------------------------------------------
% ---------------------------------------------
% 
% % sectomin=1;
% sectomin=60;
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
% WB_total_transfused = 2;
% 
% number_of_MTPs=0;
% rbc_in_MTP=4;
% plasma_in_MTP=2;
% % 
% % rbc_in_MTP=2;
% % plasma_in_MTP=4;
% 
% platlets_in_MTP=1;
% 
% mlperWB = 540;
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
% 
% % GDT_WB_CCT = 0; % CCT=0 given by default
% % GDT_WB_CCT = 1; % CCT=1 given by default
% RBC_total_transfused = 0;
% 
% % ---------------------------------------------
% % ---------------------------------------------
% % commment out above if troubleshooting: ---------
% % ---------------------------------------------
% % ---------------------------------------------
% 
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

if GDT_WB_CCT == 0
    rbc_total_transfused = WB_total_transfused;
    WB_total_transfused = 0;
end

%% Define number RBC_pulse_Table --------------------------------------------

give_rbc = zeros(phaseFourB,1);

%% Define Plasma_pulse_Table -------------------------------------------

give_plasma = zeros(phaseFourB,1);

%% Define Platelet_pulse_Table -------------------------------------------

give_platelet = zeros(phaseFourB,1);

%% Define Whole Blood pulse table -------------------------------------------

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
 
% Check which rates are not empty
isEmpty = [isempty(wb_rate2A), isempty(wb_rate2B), ...
    isempty(wb_rate3A), isempty(wb_rate3B), isempty(wb_rate3C)];
 
% Create vectors for each rate
if wb_numProdPreHosp == 0 && WB_total_transfused == 0
wb_vecs = {repmat(wb_rate2A, 1, wb_numProdPreHosp), repmat(wb_rate2B, 1, 1) ...
        repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1)};
elseif wb_numProdPreHosp == 0 && WB_total_transfused > 0
wb_vecs = {repmat(wb_rate2A, 1, 1), repmat(wb_rate2B, 1, 1) ...
        repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1)};
else
wb_vecs = {repmat(wb_rate2A, 1, wb_numProdPreHosp), repmat(wb_rate2B, 1, 1) ...
        repmat(wb_rate3A, 1, 1), repmat(wb_rate3B, 1, wb_numProd_ED), repmat(wb_rate3C, 1, 1)};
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



% I included a -1 here because equilibration ends at time t=1, and the
% pulseblood exbanded table starts at time t=1.
% so when i troubleshooted this, it was equilibration = 25,  and the rest
% of the equation = 83. but by doing start_bleed:endwb I was already
% including position 25, and going to position 84
% endwb = equilibration -1 + (PreEMS_flowtime) + (length(wb_rate2)*(Field_flowtime-1) + length(wb_rate2B)*1) + (length(wb_rate3)*(ER_flowtime-1) + length(wb_rate3B)*1) + (length(wb_rate4)*OR_flowtime)  ;
% endwb = equilibration-1 + ...
%     (PreEMS_flowtime) + ...
%     (length(wb_rate2)*(EMS_flowtime) + length(wb_rate2B)*1) + ...
%     (length(wb_rate3A)*1 + length(wb_rate3B)*(ER_flowtime) + length(wb_rate3C)*1);
% 
% give_wb(start_bleed:endwb,1) = [ zeros(1,PreEMS_flowtime) , ...
%     repmat(wb_rate2,[1,EMS_flowtime]), repmat(wb_rate2B,[1,1]), ...
%     repmat(wb_rate3A,[1,1]), repmat(wb_rate3B,[1,ER_flowtime]), repmat(wb_rate3C,[1,1]) ] ;




%% Define Red Blood Cell pulse table -------------------------------------------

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

if wb_LastProductIndexp > phaseThree
   rbc_rate2A=zeros(1, PreHosp_flowtime);
   rbc_mlpermin_EMS = mlper_rbc / (rbc_Prehosp_flowspeed * sectomin);
   rbc_numProdPreHosp = 0;
   TimeRemainder_PreHosp = 0;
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


if wb_LastProductIndexp > phaseFour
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
    ED_flowtime_afterCarryOver = phaseFour-wb_LastProductIndexp - length(rbc_rate3B);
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

if wb_LastProductIndexp > phaseFive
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
    OR_flowtime_afterCarryOver = phaseFive-wb_LastProductIndexp - length(rbc_rate4B);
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

if wb_LastProductIndexp > phaseFive
    % Calculate difference from how much longer WB is running during recovery
    OR_to_Recovery_RemainingRate = wb_LastProductIndexp - phaseFive;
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
give_rbc_result=zeros(1,wb_LastProductIndexp);
 
% Set the values based on non-empty rates
for i = find(~isEmpty)
    give_rbc_result = [give_rbc_result, rbc_vecs{i}];
end
%  Remove the 0 in give_wb initialization
give_rbc_result = give_rbc_result(2:length(give_rbc_result));

% Add time to EMS arrival to account for the time pt is bleeding without resuscitation
% give_rbc(1:(length(give_rbc_result))) = give_rbc_result ;
if rbc_PreHosp==0
    PulsebloodStart=start_bleed+Time2EMS_Arrival;
    give_rbc(PulsebloodStart+1:(PulsebloodStart+length(give_rbc_result))) = give_rbc_result ;
else
    give_rbc(1:(1+length(give_rbc_result)-1)) = give_rbc_result ;
end

% Combine vectors based on conditions






%% Define pulse_blood_expanded table w/ each rbc/pasma/platelet/wb -------------------
pulse_blood_expanded(1:phaseFourB-1,1) = give_rbc(1:phaseFourB-1) ;
pulse_blood_expanded(1:phaseFourB-1,2) = give_plasma(1:phaseFourB-1) ;
pulse_blood_expanded(1:phaseFourB-1,3) = give_platelet(1:phaseFourB-1) ;
pulse_blood_expanded(1:phaseFourB-1,4) = give_wb(1:phaseFourB-1) ;

ResusGDT.pulse_blood_expanded = pulse_blood_expanded ;
% ResusGDT.pulse_blood_expanded(1:phaseFourB,1) = give_rbc(1:phaseFourB) ;
% ResusGDT.pulse_blood_expanded(1:phaseFourB,2) = give_plasma ;
% ResusGDT.pulse_blood_expanded(1:phaseFourB,3) = give_platelet ;
% ResusGDT.pulse_blood_expanded(1:phaseFourB,4) = give_wb(1:phaseFourB) ;


% End of defined pulse_blood_expanded table -------------------------------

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
% % -------------------------------------------------------------------------
% % -------------------------------------------------------------------------