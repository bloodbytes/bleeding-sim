%% Code Description and Introduction:
% This script simulates bleeding and resuscitation for a stochastic series
% of patients. It has been seperated into several modules as follows:
%  
%  -------------------------------------------------------------------
% 1. Initialize
%   a. Set global parameters
%   b. Define Time and Phases of the Sim
%   c. Define constants
%   d. Define Stochastic (or deterministic version) of key variables
%   e. Define Interpolation Tables
%   f. Define Pulse Blood Tables for chosen resuscitation strategy 
%   g. Pick stochastic blood products
%   h. Pre-allocate "dt" (1:N) vectors
%   i. Pre-allocate "avg" (1:duration) vectors 
%  -------------------------------------------------------------------
% 2. Define/Calculate Starting conditions
%   a. Define variables from Seheult et al., 2019
%   b. Define Initial Bleeding Rate based on ATLS class
%   c. Compute chance of "Hidden Bleed" or "Trauma Induced Coagulopathy"
%   d. Initialize cardiovascular module (Jamal et al., 2014) 
%   e. Initialize Osmotic pressure module (Himeno et al., 2016)
%   f. Initialize O2 (Jamal et al., 2015) and alveolar module parameters 
%   g. Uncheck intiailization of "over_time" variables to record all values
%      of each variable at each iteration "dt" of the script. (Comment out
%      to save memory)
%  -------------------------------------------------------------------
% 3. Begin Simulation (cycle = 1:duration)
%   a. "Advanced" GDT module to update pulse blood table (Toggleable
%   on/off)
%   b. "Basic" GDT module to stop any resuscitation after surgical
%   hemostatsis (always on)
%  -------------------------------------------------------------------
% 4. Approximate solutions to differential equations (t = 1:N)
%   a. Begin the cardiovascular module (calculate each heart chambers
%   Volume, Pressure, and Flow)
%   b. Track the time in the heart cycle
%   c. Calculate arterial segments Volume, Pressure, Flow
%   d. Calculate pulmonary system volume, pressure, flow, and any third
%   spacing
%   e. Calculate total blood loss and resuscitation of iteration
%   f. Calculate change in fluid balance across the capillary (Himeno et al. 2016)
%   g. Start the fluid balance module (Seheult et al. 2019)
%   h. Run the O2 module (Toggleable on/off)
%  -------------------------------------------------------------------
% 5. Save values to track variables
%   a. save the "over_time" variables
%   b. save the "heart_Tracker" variables tracking the heart cycle
%   c. Calculate additional variables (lactate, oxygen_delivery)

%  -------------------------------------------------------------------



% The current script version is:  bleedingsim_v1_0.m 
% modified as of: datetime
% 
% Please run the "bleedingsim_XX.m" for a single deterministic patient
% Please run the "bleedingsim_XX_stochastic.m" for a stochastic patient
% 
% See Vieni, XXX, Seheult 2025 for more details.

%% Step 1: Set global parameters:
% First Set global parameters 


for pt_number = 1
% for pt_number = 3
% function bleedingSim_HPC =  bleedingSim_HPC_noparfor(pt_number, base_dir, save_dir)

base_dir = '/Users/cvieni/Documents/Path_Stram_transfusionGUI/SIM_Output/ReSubmission_data_d4_ptclmp1' ;
save_dir = 'Fig23_Deterministic';

outputdirect = fullfile(base_dir, save_dir);
if ~exist(outputdirect,'dir')
    mkdir(outputdirect); 
end

% * If running locally and you want to run multiple patients, change this variable accordingly
NumberOfPatients = 1 ;

% * "Patient Result" variable, where:
% 0 = simulation goes to completion (no need to re-index variable)
% 1 = patient expired
% 2 = patient is volume overloaded     
% 3 = patient expires due to low Hemoglobin    
% 4 = Simulation "crashes"       
PatientResult= 0 ; % Variable used to track outcome of simulation


% ---------------------------------------------
% ---------------------------------------------
% Set which modules you would like to run:
% ---------------------------------------------
% ---------------------------------------------

% * I created a "Resuscitation Strategy" variable, where you will run
% multiple resuscitation strategies for one stochastic patient (i.e. one set of random
% variables run both WB vs. CCT)

resusstrategy = "Resus_Custom" ;
% resusstrategy = "ResusWB_" ;
% resusstrategy = ["ResusCCT_"] ;
% resusstrategy = "ResusGDT" ;
% resusstrategy = ["ResusWB_", "ResusCCT_"] ;
% resusstrategy = ["ResusGDT", "Resus_Custom"] ;

% Maybe discuss with Jansen? --- can't really decide what is best. To have
% 2 separate Runs of patients (with different randomization = mimic trial)
% or do we have the same 100 patients (with same randomization = better
% comparison).
% Trying to think how I would want to write the code. And I think i want to
% have the same patients run 2x (control vs. intervention). So then i have
% "2" resus strategys that are the same except for their index
% resusstrategy = ["ResusPAMPer", "ResusPAMPer"] ; 


NumberOfProtocols = length(resusstrategy) ;

resus_cycle = 1 ; % used for index of resustrategy

for ptcycle=1:NumberOfPatients

    clearvars -except NumberOfPatients ...
        ptcycle outputdirect ...
        pt_number PatientResult ...
        NumberOfProtocols resusstrategy resus_cycle % clear all variables except these
    
    % --- comment out to STOP randomization ----
    if ischar(pt_number)
        rng_seed=str2num(pt_number) * 7919 + 1000;
    else 
        rng_seed=pt_number * 7919 + 1000;
    end
    
    rng(rng_seed);
    % --- comment out to STOP randomization ----


    % * Select whether or not to run the following modules 
    % * (0 = do NOT run module, 1 = DO run the module)
    
    % ----------- Tissue Oxygenation module ------------
    % O2_module = 0 ; % 0 = do NOT run the O2_module 
    O2_module   = 1 ; % 1 = DO run the O2_module
    % --------------------------------------------------

    % ------------ turn on/off Stochastic Run -------------
    StochasticRun       = 0;
    % StochasticRun       = 1;
    
    % Below created if/else loops so that if StochasticRun==0, then the
    % variable is predefined and NOT a "stochastic run" -> example:
    % if StochasticRun==0
        % run with deterministic variable
    % end
    % ------------ turn on/off Stochastic Run -------------
    
    % tic
    % tstart = toc;

% ---------------------------------------------------------------------
% ---------------------------------------------------------------------
%% ------------ Start of "Time and Phases" module ------------------
% ---------------------------------------------------------------------
% ---------------------------------------------------------------------
% * This module defines the "times" for which bleeding starts, resusitation starts, etc.

% variable called sectomin used for converting 60 sec/min to keep track of unit conversions
 sectomin = 60 ; 

% ----------------------------------------------------------------
% Time of resusitation phases (** In Minutes **)
% ----------------------------------------------------------------
equilibrationA_min  = 2 ; % time of pre-equilibration phase (equilibrate Jamal Variables (HR = 80) )
equilibrationB_min  = 5 ; % equilibrate with unconstrained HR
equilibrationC_min  = 10 ; % end of equilibration phase (bleeding starts)

phaseOne_min        = equilibrationC_min ; % Bleeding Starts
ConstantBleed_min   = 5; % Time for Physiologically Uncontrolled bleeding 

Time2EMS            = 10; % Time to EMS arrival
Length_AddlPreHosp  = 20; % Length of prehospital phase
Length_ED           = 30; % Length of ED phase
Length_OR           = 120; % Length of OR phase
Time2Labs           = 21; % Time to first receive labs
Length_Recovery     = 60; % Length of recovery phase

if strcmp(resusstrategy(1),"ResusPAMPer")==1
    Length_Recovery = 100; % Length of recovery phase
end

% Additional_time = 0; % Additional time at end of simulation

phaseTwo_min = Time2EMS + equilibrationC_min ; 
phaseThree_min = Length_AddlPreHosp + phaseTwo_min ; 


% The PAMPer trial gives a specific range for how long the prehospital setting is: Table S16
% Since the p value is non-significant (0.28) i just used the min and max of the IQR in the 2nd table
if strcmp(resusstrategy(1),"ResusPAMPer")==1
    
    % PAMPer Trial: Table S16 - Comparison of transfer and scene patients
    % Transfer patients (n=111) and Scene Patients (n=390)

    TransferVsScene = rand(1);
    TransferVsScene = TransferVsScene <= (111/390); % 0 = Transfer; 1 = Scene

    % Described as "Prehospital time in minutes from qualifying vital signs, median (IQR)"
    % So that means ***FROM*** vital signs (so EMS must have already arrived to take vitals)
    % Transfer: 52 (40.5,70.5)
    % Scene: 39 (31, 49)

    if TransferVsScene == 0
        % Prehospital time for @ Transfer patients (rounded up)
        Prehospital_Time_min = 41;
        Prehospital_Time_max = 71;
    else
        % Prehospital time for @ Scene patients
        Prehospital_Time_min = 31;
        Prehospital_Time_max = 49;
    end

    Length_AddlPreHosp = round( (Prehospital_Time_max-Prehospital_Time_min)*rand + Prehospital_Time_min ) ;   

    phaseThree_min = Length_AddlPreHosp + phaseTwo_min;

    if StochasticRun==0
        phaseThree_min = 40 + phaseTwo_min ;
    end
end

phaseFour_min = Length_ED + phaseThree_min ;  % Length of ED phase + t @ start of ED phase
phaseFourB_min = Time2Labs + phaseFour_min ; %
phaseFive_min =  Length_OR + phaseFour_min ; % length of Recovery phase (patient transitions to floor for recovery)
phaseSix_min = Length_Recovery + phaseFive_min ; % 

surgical_hemostasis_minimum = phaseFourB_min+10;
surgical_hemostasis_maximum = phaseFive_min;
surgical_hemostasis_min = round( (surgical_hemostasis_maximum-surgical_hemostasis_minimum)*rand + surgical_hemostasis_minimum ) ;   

% ------- comment out to randomize -----------
if StochasticRun==0
    Time2SurgicalHemostasis = 100 ; % ~ 20 min before end of OR phase when surgeon clamps blood vessel
    surgical_hemostasis_min = Time2SurgicalHemostasis + phaseFour_min ; % ~ 20 min before end of OR phase when surgeon clamps blood vessel
end
% ------- comment out to randomize -----------

% for now just keep surgical hemostasis 20 min before phaseFive
Time2SurgicalHemostasis = 100;
surgical_hemostasis_min = Time2SurgicalHemostasis + phaseFour_min ;

% ----------------------------------------------------------------
% --- Convert resusitation phases from "minutes" to "seconds" ----
% ----------------------------------------------------------------

% Time of equilibration phases
equilibrationA = equilibrationA_min*sectomin ; % time of "pre" equilibration phase -> HR module needs to equilibrate with Jamal's original params.
equilibrationB = equilibrationB_min*sectomin ; % "Total" time of equilibration phase (equilibration for total of 10min)
equilibrationC = equilibrationC_min*sectomin ; % "Total" time of equilibration phase (equilibration for total of 10min)

% Time of resusitation phases
%phaseOne = equilibrationC ; %bleeding has started, but no products given 
%phaseTwo = phaseTwo_min*sectomin + equilibrationC ; % prehospital
%phaseThree = phaseThree_min*sectomin + equilibrationC  ; % ER phase
%phaseFour = phaseFour_min*sectomin + equilibrationC  ; % OR phase
%phaseFourB = phaseFourB_min*sectomin + equilibrationC ; 
%surgical_hemostasis= surgical_hemostasis_min*sectomin + equilibrationC ; % surgical hemostasis
%phaseFive = phaseFive_min*sectomin + equilibrationC ; % Recovery phase
%phaseSix = phaseSix_min*sectomin + equilibrationC ; % End of Sim

% See notation above about the phase definitions (length vs. time point)
phaseOne        = equilibrationC ; 
phaseTwo        = phaseTwo_min*sectomin; 
phaseThree      = phaseThree_min*sectomin  ; 
phaseFour       = phaseFour_min*sectomin  ;
phaseFourB      = phaseFourB_min*sectomin ; 
surgical_hemostasis= surgical_hemostasis_min*sectomin ;
phaseFive       = phaseFive_min*sectomin ;
phaseSix        = phaseSix_min*sectomin ; 

duration = phaseSix_min*sectomin + equilibrationC; % 
MinuteTime = duration/sectomin; % Variable to keep track of "Minute"

O2ModuleFrequency = 0.5 * sectomin ; % where 1 = the number of minutes between each run (i.e. run every minute)

DefinedBleedTime=equilibrationC + ConstantBleed_min*sectomin; % This is the amount of time that bleeding occurs "unaffected"/constant and J_bleed=J_bleedInitial

% ------------------------------------------
% N = number of timesteps within each "cycle" or "second";
% for speed purposes this has been the lowest i have been able to go for N
% and still get real values (reduced from N=1000 in Jamal et al., 2014)
% N=1000;
N=500; 
% -----------------------------------------

SimTimeSave=[equilibrationA_min, equilibrationB_min, equilibrationC_min, ...
    equilibrationC_min, phaseTwo_min, phaseThree_min, phaseFour_min, ...
    phaseFourB_min, surgical_hemostasis_min, ...
    phaseFive_min, phaseSix_min, duration, ...
    ... %Time2 variables are repetitive but helpful for me to contextualize
    Time2EMS, Length_AddlPreHosp, Length_ED, ...
    Length_OR, Time2Labs, Length_Recovery];

% end of "Time and Phases" module ------------------------------------

% End_timeandphases = toc ;

% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
%%  ------------------- Define Constants Module ---------------------------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% * This module defines all the intial constants in the script. 

% Useful conversions to help track unit conversions throughout code (there
% is redundancy here on purpose for clarity)
ugtog = 1e6 ; % micro grams to grmas
dLtouL = 1e5 ; % deciliter to micro liter
dLtomL = 100 ; % deciliter to milliliter
uLtomL = 1000 ; % micro liter to milliliter
sectoms = 1000; % seconds to milliseconds
cmtoum = 1e4; % Centimeters to um
cmtomm = 10; % Centimeters to mm
cmtom = 100; % Centimeters to meters
mmtom = 1000; % Millimeters to meters
mmtoum = 1000; % Millimeters to micrometers
LtomL = 1000 ; % Liters to milliliters
LtodL = 10 ; % Liters to dL
mintohr = 60; % minutes to Hours


% ------------------------------------------
% Key Resuscitation strategy constants
% ------------------------------------------

% ----------------------------------------
% Change these variables to change the number of blood products transfused
% ----------------------------------------
WB_total_transfused=2;
number_of_MTPs=1;
rbc_in_MTP=6;
plasma_in_MTP=6;
platlets_in_MTP=1;

% Speeds below in MINUTES (ex. ER flowspeed = 1 bag in 8 min)  

if strcmp(resusstrategy(1),"ResusPAMPer") == 1
    crystalloid_mlmin = 0 ; % defined later in resus strategy 
else
    % crystalloid_mlmin = 0; % given in ml/min
    crystalloid_mlmin = 50; % given in ml/min
end

WB_Prehosp_flowspeed=12;
RBCPlasma_Prehosp_flowspeed=12;
Prehosp_flowspeed=12;
Crystalloid_flowspeed = 10;
crystalloid_bag_volume = 500; % Ml in one bag of crystalloid (Should ultimately be stochastic)
ED_flowspeed=8;
OR_flowspeed=6;
Recovery_flowspeed=12;
TimeToChangeBag=2;
OR_TimeToChangeBag=1;

mlper_WB = 540;
mlper_rbc = 378;
mlper_plasma = 234;
mlper_plt = 345;


% ------------------------------------------------------------
% --Account for Large Bore Needles for transfusion -----------------
% ------------------------------------------------------------
% Given original time frame of 12 minutes for 1x RBC we just would not be
% able to get 1-2 RBC + 1L of crystalloid in a patient in ~20-30min
% prehospital time. So we wanted to make the sim a little more realistic,
% and UPMC trauma helicopter has access to 16g or 18g needles. Looking up
% the flow rate:
% 1. 18g needle can achieve ~90ml/min
% 2. 16g needle can achieve ~180ml/min
% Assuming RBC is 450ml -> That would be between 2.5 and 5 minutes
% So either each unit can be different w/ stochastic choice of between 3-5,
% or whats probably easier to simulate is just at the start a random choice
% of 3, 4, 5min for 1 prehospital RBC/plasma

if strcmp(resusstrategy(1),"ResusPAMPer") == 1
    % Generate a single random integer between min and max (inclusive)
    Prehosp_flowspeed=randi([3, 5]);
    RBCPlasma_Prehosp_flowspeed=Prehosp_flowspeed;
    % Crystalloid_flowspeed=450 / Prehosp_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
end

% ------------------------------------------------------------
% --End of Account for Large Bore Needles for transfusion -----------------
% ----------------------------------------------------------------


% -------------------------------------------------------------------------
% -- Define whether to give blood products in the prehospital phase -------
% -------------------------------------------------------------------------
% * 0 = NO product in prehospital phase
% * 1 = YES product in prehospital phase

% crystalloid_prehosp=0;  
crystalloid_prehosp=1;


wb_numProdPreHosp = 0;
% wb_numProdPreHosp = 1; 

rbc_PreHosp = 0;
% rbc_PreHosp = 1; 

plasma_PreHosp = 0; 
% plasma_PreHosp = 1; 
% ----------------------------------------
% ----------------------------------------
% ----------------------------------------

% ----------------------------------------
% ---- GDT module parameters -----
% If doing ->> resusstrategy = "ResusGDT" ;
% Change these variables to change the thresholds for when blood products are transfused
% ----------------------------------------
% ----------------------------------------

%  ---------
%  Thinking through what clinical trial i'd want to see, we would probably
%  want to ultimately test 4 conditions. WB vs. CCT in the "prehospital"
%  phase (or pre-ED) and WB vs CCT in "GDT"/"OR" phase (post-ED)
% So the structure of this module is:
% 1. Define a normal pulse blood table where 2 units of WB vs. 2 units of
% RBC are given in the ED/prehospital (pre ED variable)
% 2. Run the GDT module where we replace with either WB or CCT depending on
% patient parameters (postED variable)

GDT_WB_CCT_preED = 0; % if 0 = give CCT as GDT
% GDT_WB_CCT_preED = 1; % if 1 = give WB as GDT therapy

GDT_WB_CCT_postED = 0;
% GDT_WB_CCT_postED = 1;

%  ------------------------------
%  Thresholds used in GDT module
SBP_minGDT=80;
MAP_minGDT=70;
Hb_min_GDT=8;
Hb_moderate_GDT=10;
INR_low_GDT=1.6;
INR_high_GDT=2.0;
Adjusted_platelet_low_GDT=50000;

t_labs = 15;

% ----------------------------------------
% ----------------------------------------
% ----------------------------------------

% Definition of heart chambers
% 1 = Left Ventricle
% 2 = Right Ventricle
% 3 = Left atrium 
% 4 = Right Atrium
la=3; % left atrium
lv=1; % left ventricle
ra=4; % right atrium
rv=2; % right ventricle

% ---------------------------------------
% ---------------------------------------
% Table 2.1 in Jamal Siam thesis:
% 1. Hearts systolic function (Elastance (En), Emax, V0) 
% 2. Diastolic Function (D)
% 3. Resistance (Rv: mmHg.sec/ml)
% ---------------------------------------
% ---------------------------------------

% Emax = systolic function of LV (ejection max) [LV<-2, RV<-1, LA<-1, RA<-0]
% Barnea/Sheffer 1992 -> Emax = "Contractility index"
% from Barnea/Sheffer 1992 -> they cite #12 and #13
% #12: Instantaneous Pressure-Volume Relationship of the Canine Right Ventricle
% by W. LOWELL MAUGHAN, ARTIN A. SHOUKAS, KIICHI SAGAWA, AND MYRON L. WEISFELDT
% Table 2: emax range in 8 dogs is 1.73 to 3.29 with an SD 0.6
% https://www.ahajournals.org/doi/pdf/10.1161/01.RES.44.3.309
% Emax units: (mm Hg/ml)

% ---- original -----
% Emax=[2.0, 1.0, 1.0,0.6] ;
% ---- original -----
Emax_mean = 2.0 ;
Emax_std = 0.6;
Emax_LV = ( ((Emax_mean+Emax_std)-(Emax_mean-Emax_std))*rand + (Emax_mean-Emax_std) ) ;
Emax=[Emax_LV, 1.0, 1.0,0.6] ;

% ------- comment out to randomize -----------
if StochasticRun==0
    Emax=[2.0, 1.0, 1.0,0.6] ;
end
% ------- comment out to randomize -----------

ESPVR(1:duration)=0 ;
PlV_at_min(1:duration)=0 ;
VlV_min_val(1:duration)=0 ;
Enor_cycle(1:N,1:4)=0;
Enor_cycle_avg(1:duration,1:4)=0;
Pdia(1:N,1:4)=0;
P_systole(1:N,1:4)=0;
P_chamber(1:N,1:4)=0;
Pdia_avg(1:duration,1:4)=0;
P_systole_avg(1:duration,1:4)=0;
P_chamber_avg(1:duration,1:4)=0;

% https://www.ahajournals.org/doi/abs/10.1161/01.CIR.76.1.32
% Isochronal Emax ranged from 3.38 to 6.73 mm Hg/ml (mean 5.48 +/- 1.23 [SD] mm Hg/ml) 
% and the volume-axis intercepts at zero pressure ranged from -2 to 51 ml (mean 18 +/- 16 ml

% https://www.sciencedirect.com/science/article/pii/0002914979903618
% another paper where Emax ranges from ~2 to 12
% Using Emax of 10 -> and the equation peak:
% ( LV systolic pressure / end systolic volume - 0.07 ) / 1.11 = Emax
% ((115/25)-0.07)/1.11 = Emax = ~4.08

% normalized Elastance -> From Barnea And Sheffer 1992 -> Appendix
En_LeftVentricle = [0.158, 2.685, -1.841];
En_Atrium = [0.05, 0.85, -0.65]; % Reference from Jansen - 20250214 - Teams message
En_rightvent = [-1.934, 6.568, -3.374] ;

% ------------
% Valve resistances (mmHg.sec/ml)
R_valve = [0.0004, 0.0004, 0.004, 0.0004];
% Based on heart IDs:
% 1. LV -> 1 = Aortic valve = 0.0004
% 2. RV -> 2 = Pulmonic valve = 0.0004
% 3. LA -> 3 = Mitral valve = 0.004
% 4. RA -> 4 = Tricuspid valve = 0.0004
% ------------

% CV 6-30-23 -> still not 100% clear what this is...
% 2/4/24 -> I think it is "valve resistance" -> from thesis:
% "Chamber (k) ejects blood through the chamber"s valve resistance (𝑅𝑘𝑣), Eq.2.6"
Kv = [0.0003, 0.0003, 0, 0];
% Valve resistance over time? -> ( Left_Ventricle(2,t)-Pseg(1,t) ) / Left_Ventricle(2,t)

% ---- original (Jamal et al., 2014) -----
% Left diastolic function
% D(1,1:3)=[7,0.15,0.025];
% D(3,1:3)=[7.0,0.15,0.09];

% Right diastolic function
% D(2,1:3)=[7.0,0.06,0.025];
% D(4,1:3)=[7.0,0.15,0.08];
% ---- original (Jamal et al., 2014) -----
D_thesis = [0.0375, 0.1525, 7, 0.025; ...
            0.06, 0.025, 7.0, 0.025; ...
            0.15, 0.09, 7.0, 0.09; ...
            0.15, 0.08, 7.0, 0.08] ;

% From Jamal's thesis: Table 2.2 pg 41:
% A0,A1,A2,A3 are used to calculate elastance in (mmHg/ml)
%pressure-volume cubic relation parameters from Excel 
a0=[-118.3, -127.5, -155.6, -203.3, -277.3, -404.8, -578, -915.3, -2211];
a1=[44.27, 25.77, 25.48, 42.3, 73.76, 138.5, 480.8, 465.7, 1492];
a2=[-3.848, -1.245, -1.068, -2.425, -5.758, -14.64, -127.2, -76.97, -332.4];
a3=[0.144, 0.025, 0.018, 0.057, 0.18, 0.602, 12.7, 4.64, 25.72];

% Transpose elastanace to precompute and save time repeatedly transposing matrix
a0_trans=[-118.3, -127.5, -155.6, -203.3, -277.3, -404.8, -578, -915.3, -2211]';
a1_trans=[44.27, 25.77, 25.48, 42.3, 73.76, 138.5, 480.8, 465.7, 1492]';
a2_trans=[-3.848, -1.245, -1.068, -2.425, -5.758, -14.64, -127.2, -76.97, -332.4]';
a3_trans=[0.144, 0.025, 0.018, 0.057, 0.18, 0.602, 12.7, 4.64, 25.72]';


% ----- original ------
 viscos_fac=0.31855; 
 % from BarneaSheffer19992 -> eq. 8 -> u_r=0.32*e^2.6*Hct
% ----- original ------
% Alternative blood viscosity formula for high/low shear rates (uses Hct and total protein): https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5409952/


% ------------------------------------------------------
% Lymph Flow scaling factor (Himeno et al, 2016) ----- 
% * scaling factor "s" used in eq. 12 of Himeno et al 2015, originally given as ul/ms 
% -> convert to ml/s and still 9.7922e-12

scaling_fact = 9.7922e-12 ;   % ORIGINAL
% ------------------------------------------------------

% ------------------------------------------------------
% Seheult et al., 2019 -------------------------------- 
% * Osmole change parameters have an exponential term which decreases
% over the course of the simulation. To save computational time i am 
% precomputing these "decay_factors"
% Ex (045 decay): Plasma_Dextrose_Osmoles_Metabolized[i] <- if(Plasma_Dextrose_Osmoles[i-1]/PV[i-1] > 80/100/198) (Plasma_Dextrose_Osmoles[i-1]- Plasma_Dextrose_Osmoles[i-1]*exp(-0.045)) else 0
% Ex (09 decay):  Plasma_Osmoles[i] <- Plasma_Osmoles[i-1] + Osmolarity[1]*Plasma_transfusion_rate[i] + CPD_Osmolarity*CPD_rate_calculator_infused[i] + AS_Osmolarity*AS_rate_calculator_infused[i] + 286.44*Crystalloid_rate_calculator[i]/1000 - Bleeding_rate[i-1]*(PV[i-1]/(PV[i-1]+RBCF[i-1]))*Plasma_Osmolarity[i-1] - Osmoles_change[i]*(1-exp(-0.09)) - Plasma_Dextrose_Osmoles_Metabolized[i]

decay_factor_045=1-exp(-0.00076271);
decay_factor_09=1-exp(-0.09);
% ------------------------------------------------------
% ------------------------------------------------------


% ------------------------------------------------------
% use for goal directed therapy module (GDT)
  n=0 ;
  m=0 ;
  BP_ender=0; % variable to track if BP >120 -> once this happens no more blood products are given for the rest of the sim (XX_numprod = 0)
% ------------------------------------------------------
% ------------------------------------------------------

% -----------------------------
% --- O2 Module constants ------
% -----------------------------

% constants at the top of segment center module
tissue_layers=10; % Tissue radial elements from Jamal 2015 table 1
capillary_segments=50; % -> Capillary and tissue axial divisions from Jamal 2015 table 1
t_elem = tissue_layers*capillary_segments;
cap_length=0.03; % cm -> Capillary, tissue cylinder length from Jamal 2105 table1 ---> eq uses 0.6 mm  instead of 0.3mm we 

% ------------------------------------------------------
r_capillary(1:duration)=0; 
r_capillary(1:equilibrationC)=3.24e-4; % -> Capillary radius from Jamal 2015 table 1
% ------------------------------------------------------

r_tissue=3.25e-3; % -> Tissue cylinder radius from Jamal 2015 table 1
% Jamal 2015 gets value from ->  Sharan et al 1997 (A two layer model...)
% Table 1 -> which gets value from conference paper: Reneau, Bruley,
% Knisely 1967 (A Mathematical Simulation of Oxygen Release ....)

% diffusion parameters
% both αc (Blood oxygen solubility) and αt (Tissue oxygen solubility) are defined as 3 × 10−5 mLO2/mL mmHg
PO2_t_solubility=3e-5; % alpha_c/alpha_t blood oxygen solubility

% Oxygen Diffusion Through Natural Extracellular Matrices: Implications for Estimating "Critical Thickness" Values in Tendon Tissue Engineering
% 2018, androjna et al.
% -> median 2.5*e-5; 25% =2.1e-5, 75% = 2.9e-5
PO2_t_D_25 = 2.1e-5;  
PO2_t_D_75 = 2.9e-5; 
PO2_t_D=((PO2_t_D_75-PO2_t_D_25)*rand + PO2_t_D_25 ) ; 
% At this point stochastic PO2_t_d seems to break the code???

% Tissue oxygen diffusion (D_t | Dt): 1.7e-3 cm^2 * sec^-1 in Jamal 2015 and thesis
% THIS IS PROBABLY A TYPO. SHOULD BE e-5
% ------- comment out to randomize -----------
PO2_t_D = 1.5e-5; % 
% ------- comment out to randomize -----------

% Jamal's citation is broken; this seems close
% https://link.springer.com/article/10.1007/BF02367083
% Guo-Fan Ye 1994

% PO2_c_D = 4.4e-6; % Mass transfer coefficient kt from Jamal 2015 table 1 -> units mLO2/(cm2 s mmHg)
% PO2_c_D=PO2_t_D; % capillary oxygen diffusion

% below is pulmonary equivalent of pulm_PO2_t_D
% From:
% https://www.scirp.org/html/1-2600771_32108.htm#:~:text=The%20diffusion%20coefficient%20of%20O,confined%20to%20the%20larger%20pores.
% Effect of Air Content on the Oxygen Diffusion Coefficient
pulm_PO2_tissue_Diffusion = 1.98e-1;  % 1.98 × 10−5 m2·s−1

% Oxygen Solubility in alveolar space -----------
% units of mlO2 * ml^-1 * mmHg ^-1
pulm_PO2_tissue_solubility = 1 ;

% ----------------------------------------------------------------------
% ----------- Stochastic variation in Lactate Clearance --------------
% ----------------------------------------------------------------------

% https://www.sciencedirect.com/science/article/pii/S0735675718302031?casa_token=ndqMfV8vOw8AAAAA:AyXKGOt2-6MAVAU3n8aMZU4wqW22gsXWjsE2QB9dw3YjsT3kDK0wMU1PVCIeWngVA9Lo0sTcux4
% The average absolute rate of lactate clearance was 0.70 mmol/dL/h (25th–75th percentile: 0.07–0.72 mmol/dL/h)
% Lactate clearance: 0.70 mmol/dL/h
lactate_clearance_25perc = 0.07 ;
lactate_clearance_75perc = 0.72 ;
lactate_clearance =  (lactate_clearance_75perc-lactate_clearance_25perc)*rand() + lactate_clearance_25perc ;

% ------ comment out to randomize ----------
if StochasticRun==0
    lactate_clearance = 0.70; % Qc in paper: "normal operation steady state capillary-beds blood flow were scaled to obtain a normal capillary blood flow"
end 
% ------ comment out to randomize ----------

% ----------------------------------------------------------------------
% ----------- Stochastic variation in Capillary blood flow --------------
% ----------------------------------------------------------------------
% Ivanov, 1981: Blood Flow Velocity in Capillaries of Brain and Muscles and Its Physiological Significance 
% https://www.sciencedirect.com/science/article/pii/0026286281900844

Qbfrequency= [ repmat(0.2,1,5), repmat(0.4,1,15), repmat(0.6,1,24), repmat(0.8,1,18), ...
               repmat(1.0,1,20), repmat(1.2,1,8), repmat(1.4,1,5), repmat(1.6,1,4), repmat(1.8,1,1),];
QbIndex=randi([1,length(Qbfrequency)],1);
Qb_mm_s=Qbfrequency(QbIndex);

CapillaryVolume = pi*cap_length*r_capillary(1)^2; % order of 9e-9e-8 /
Qb(1:duration)= Qb_mm_s * CapillaryVolume;

% ------ comment out to randomize ----------
Qb(1:duration)=7.7e-9; % Qc in paper: "normal operation steady state capillary-beds blood flow were scaled to obtain a normal capillary blood flow"
% ------ comment out to randomize ----------

Qb_dt(1:N)=0;
Qb_dt(1)=Qb(1);
Qb_pulm(1:duration) = Qb(1);

% ----------------------------------------------------------------------
% ---- Adair Table-----------------------------------------------
% ----------------------------------------------------------------------

maxO2 = 150 ; % upper limit of pO2's to cycle through
% maxO2 = 200 ; % upper limit of pO2's to cycle through
pO2 = 1:1:maxO2 ;
Adair_table(1:maxO2)=0 ;

% Reference: Li, Yipintsoi, Bassingthwaighte, 1997. Nonlinear model for capillary-tissue oxygen transport and metabolism
% https://link.springer.com/article/10.1007/BF02684839

adair_a1=0.01524 ; % unitless
adair_a2 = 7.10e-05 ; % unitless
adair_a3=0 ; % unitless
adair_a4 = 2.70e-6 ; % unitless

for i=1:maxO2
    % Step 1: Use pO2 to calculate value for Adair equation --
    pO2exp = [pO2(i), pO2(i)^2, pO2(i)^3, pO2(i)^4] ; % save pO2 to exponent to reduce time searching for order of operations
    numerator = adair_a1*pO2exp(1) + 2*adair_a2*pO2exp(2) + 3*adair_a3*pO2exp(3) + 4*adair_a4*pO2exp(4) ;
    % denominator = 4*(1 + adair_a1*pO2exp(1)  + 2*adair_a2*pO2exp(2) + 3*adair_a3*pO2exp(3) + 4*adair_a4*pO2exp(4)) ;
    denominator = 4*(1 + adair_a1*pO2exp(1)  + adair_a2*pO2exp(2) + adair_a3*pO2exp(3) + adair_a4*pO2exp(4)) ;
    Adair_table(i) = numerator / denominator ;
end

SaO2_pred = @(pO2) (adair_a1.*pO2 + 2*adair_a2.*pO2.^2 + 3*adair_a3.*pO2.^3 + 4*adair_a4.*pO2.^4) ./ ...
    (4*(1 + adair_a1.*pO2 + adair_a2.*pO2.^2 + adair_a3.*pO2.^3 + adair_a4.*pO2.^4));

% ----------------------------------------------------------------------
% Content-inversion table setup (fixed grid, alpha_c and Hb_cap applied
% per-substep since Hb_cap depends on time-varying Hct/MCHC)
% ----------------------------------------------------------------------
pO2_grid_content = (0:0.1:200)';          % wide enough for both circuits' physiological range
SaO2_pred_grid = SaO2_pred(pO2_grid_content);  % computed ONCE — reused every substep


% ----------------------------------------------------------------------
% ---- Adair Table-----------------------------------------------
% ----------------------------------------------------------------------


% Casey added this from Jamal 2015 table 1. I could not find reference for this value anywhere...
% Hgb_density = 34 ; % unit: g/dL
Hgb_density = 0.34 ; % unit: g/mL
alpha_c = 3e-5 ; % alpha_c/alpha_t (PO2_t_solubility) blood oxygen solubility
O2_Hb = 1.34 ; % Hemoglobin O2 content: mLO2/g

PaO2(1:duration)=0;
SaO2(1:capillary_segments,1:N)=0 ; 
Ox_deliv_perkg(1:duration)=0;

PO2_consumption_body_baseline = 0;
O2_debt_tracker = 0;

% End_constantmodule = toc ;

% ------------------------------------------------------------------------
% ------------------------------------------------------------------------
%% --- Define Key stochastic parameters (Age, Sex, Hct, etc.) ------------
% ------------------------------------------------------------------------
% ------------------------------------------------------------------------

% * Use this module to stochastically pick a value for the following
% parameters:
% - Patient Age
% - Heart Rate (HR)
% - Patient Sex
% - Hematocrit (varies by age & sex)
% - Height/weight (covariate)
% - Fibrinogen, INR, Adjusted Platelet Count
% - ATLS Class
%   * Bleeding_rate, HiddenBleed, and TIC are function of ATLS class

% -----------------------------
% ------Patient Age -----------
% -----------------------------

% Patient Age: % Age Range percentiles for CensusAgerange based off US 2020 Census
% (https://www.census.gov/topics/population/age-and-sex/data/tables.2020.List_897222059.html#list-tab-List_897222059)

CensusAgerange= [ repmat(20,1,65), repmat(25,1,71), repmat(30,1,68), repmat(35,1,66), repmat(40,1,61), ...
    repmat(45,1,60), repmat(50,1,61), repmat(55,1,65), repmat(60,1,65), ...
    repmat(65,1,54), repmat(70,1,45), repmat(75,1,31), repmat(80,1,20), repmat(85,1,18) ];

CensusIndex=randi([1,length(CensusAgerange)],1);
PtAge = CensusAgerange(CensusIndex) + randi([0,4],1,1);
% End of US Census is age range of 85 and over. I adjusted so that our
% model goes up to age 100 (which i arbitrarily chose)
if PtAge >= 85
    PtAge = PtAge+randi([0,11],1,1);
end

% ------ comment out to randomize ----------
if StochasticRun==0
    PtAge = 50 ;
end
% ------ comment out to randomize ----------

% ------------------------------------
% Calculate Heart Rate, Patient Age, and maximum allowed HR ---------------------------
% ------------------------------------

%-> https://journals.lww.com/jtrauma/FullText/2007/04000/Heart_Rate__Is_It_Truly_a_Vital_Sign_.2.aspx
% Article has HR for 10,825 patients who presented to the ED
% Random number around mean without cutoffs:
% HR(equilibrationA:equilibrationC)=round(19.2*randn(1,1) + 91.4); % mean 91.4; std=19.2
lower_bound = 60; % Casey arbitrarily set lower bound of 60 bpm (normal reference) to prevent arbirtrarily low values
mu = 91.4; % Mean
sigma = 19.2; % Standard deviation
upper_bound = 130; % Casey arbitrarily set upper bound of 2 Standard deviations (130 bpm) to prevent arbirtrarily high values
% Generate and clip normally distributed values efficiently
Stochastic_HR = round(min(max(mu + sigma * randn(1,1), lower_bound), upper_bound));

% ------ comment out to randomize ----------
if StochasticRun==0
    Stochastic_HR=round(91.4); % mean 91.4; std=19.2
end
% ------ comment out to randomize ----------

% HR_ER = HR_resting ; % potentially modify to reflect on scene vs. at site?
% https://journals.lww.com/jtrauma/Fulltext/2006/02000/Heart_Rate_Variability_and_Its_Association_with.19.aspx
% Article has HR for 15 patients who died vs average HR for 15 patients who lived in trauma

% -----------------------------
% ------Max and Minimum Allowed HR --------
% -----------------------------

HRmaxAge = 220 - PtAge; % in bpm - https://www.cdc.gov/physicalactivity/basics/measuring/heartrate.htm#:~:text=To%20estimate%20your%20maximum%20age,beats%20per%20minute%20(bpm)
% set a minimum resting heart rate of 50
HRminAllowed = 50 ; % Can change as needed, but i think we want to include a minimum HR to prevent an unrealistic random fluctuation
% HRminAllowed = 55 ; % Can change as needed, but i think we want to include a minimum HR to prevent an unrealistic random fluctuation

Stochastic_HR = min(max(Stochastic_HR,HRminAllowed),HRmaxAge);

% if Stochastic_HR > HRmaxAge
%     Stochastic_HR = HRmaxAge ;  % in case random HR is greater than max allowed HR
% elseif Stochastic_HR < HRmaxAge   % in case random HR is greater than max allowed HR
%     Stochastic_HR = HRminAllowed ;  % in case random HR is less than min HR
% end

% -------------------------------------------------------------------------
% -- End of calculate Heart Rate, Patient Age, and maximum allowed HR -----
% -------------------------------------------------------------------------d

% ----------
% Sex
% ----------
% ptsex = randi(2,1,1)-1 ; % 0 = Male; 1 = Female

% or using: https://wisqars.cdc.gov/reports/?o=NFI&y1=2022&y2=2022&d=0&i=0&m=3000&g=00&s=1&a=ALL&g1=0&g2=199&a1=0&a2=199&r1=INTENT&r2=NONE&r3=NONE&r4=NONE&adv=true
% CDC WISQARS
% All Intents All Causes Nonfatal Emergency Department Visits and Rates per 100,000
% 2022 Fatal injuries in all ethnicity, age 20-85+:
% Male:203968
% Female:87603
% Data Years: 2022, United States, 20 to 24 through 85+, Disposition: All Cases
% Male: 10893116
% Female: 9297895
%SexPercentile= [ repmat(0,1,542), repmat(1,1,458) ];

% https://onlinelibrary.wiley.com/doi/10.1111/trf.18240
% Sex-based disparities in low-titer O whole blood utilization and mortality among severely injured trauma patients
% Clayton et al., 2025
% The younger cohort included 21,192 females and 75,517 males, and the older cohort included 19,761 females and 40,924 males.

if PtAge <50
	SexPercentile= [ repmat(0,1,797), repmat(1,1,203) ];
else 
	SexPercentile= [ repmat(0,1,724), repmat(1,1,276) ];
end

Sex_Index=randi([1,length(SexPercentile)],1);
ptsex=SexPercentile(Sex_Index);

% ------ comment out to randomize ----------
if StochasticRun==0
    ptsex=0 ; % 0 = Male; 1 = Female
    % ptsex=1 ; % 0 = Male; 1 = Female
end
% ------ comment out to randomize ----------

% ----------
% Hematocrit
% ----------
Hct(1:duration)=0 ;
% Hct(1:equilibrationC)=0.043*randn(1,1) + 0.418 ; % mean = 41.8, sd=4.3
% Jansen's original data does not have HCT corrected by sex. Women should have lower HCT
% https://www.researchgate.net/profile/George-Cembrowski/publication/8631934_Complete_Blood_Count_Reference_Interval_Diagrams_Derived_from_NHANES_III_Stratification_by_Age_Sex_and_Race/links/5c3d6b1c458515a4c726d08f/Complete-Blood-Count-Reference-Interval-Diagrams-Derived-from-NHANES-III-Stratification-by-Age-Sex-and-Race.pdf?_sg%5B0%5D=started_experiment_milestone&origin=journalDetail&_rtd=e30%3D
% May not be the best study but splits HCT between men/women (and race, I
% saved "white")
% http://www.mylaboratoryquality.com/hematocritwm2.pdf - white male
% http://www.mylaboratoryquality.com/hematocritwf2.pdf - white female
% used plot digitizer to get exact Hct values (rounded to 10th decimal) https://plotdigitizer.com/app

if ptsex ==0 
    if PtAge >= 18 && PtAge <= 25
        Hct_SexAge = 45.8;
    elseif PtAge > 25 && PtAge <= 35
        Hct_SexAge = 44.1;
    elseif PtAge > 35 && PtAge <= 45
        Hct_SexAge = 44.0;
    elseif PtAge > 45 && PtAge <= 55
        Hct_SexAge = 44.0;
    elseif PtAge > 55 && PtAge <= 65
        Hct_SexAge = 43.7;
    elseif PtAge > 65 && PtAge <= 75
        Hct_SexAge = 43.3;
    elseif PtAge > 75
        Hct_SexAge = 42.1;
    end
elseif ptsex ==1
    if PtAge >= 18 && PtAge <= 25
        Hct_SexAge = 38.8;
    elseif PtAge > 25 && PtAge <= 35
        Hct_SexAge = 39.4;
    elseif PtAge > 35 && PtAge <= 45
        Hct_SexAge = 39.8;
    elseif PtAge > 45 && PtAge <= 55
        Hct_SexAge = 39.7;
    elseif PtAge > 55 && PtAge <= 65
        Hct_SexAge = 39.7;
    elseif PtAge > 65 && PtAge <= 75
        Hct_SexAge = 40.2;
    elseif PtAge > 75
        Hct_SexAge = 39.7;
    end
end

Stochastic_Hct=0.043*randn(1,1) + (Hct_SexAge/100) ; % mean = 41.8, sd=4.3

% ------ comment out to randomize ----------
if StochasticRun==0
    Stochastic_Hct=0.418 ;
end
% ------ comment out to randomize ----------

Hct_start=Stochastic_Hct;

% --------------------
% --------------------
% Height & Weight
% --------------------
% --------------------

% Height and weight have been implemented as: Multivariate normal random numbers
% Height and weight should be random, but also have some correlation
% I.e. a very tall person tends to be heavier

% ----------
% Weight
% ----------
% Based on 2015-2016 data
average_weight = 89.7 ; % https://stacks.cdc.gov/view/cdc/61430 -> Fryar 2018 -> 2016 avg weight 20 and older

% frist glance finding rho for height and weight:
% https://digitalrepository.trincoll.edu/cgi/viewcontent.cgi?article=1378&context=facpub
rho_male = 0.4716;
rho_female = 0.5387;


if PtAge <= 39 && ptsex == 0
    weight_mean = 89.3 ; 
    weight_std =1.4 ; % women: 76.0 +-0.8 ; men 89.3 +- 1.4
    rho=rho_male;
elseif PtAge <= 39 && ptsex == 1
    weight_mean=76.0 ;
    weight_std=0.8; % women: 76.0 +-0.8 ; men 89.3 +- 1.4
    rho=rho_female;
elseif PtAge >= 40 && PtAge <= 59 && ptsex == 0
    weight_mean = 91.1 ; 
    weight_std = 0.9 ; % women: 80 +-1.4 ; men 91.1 +- 0.9
    rho=rho_male;
elseif PtAge >= 40 && PtAge <= 59 && ptsex == 1
    weight_mean = 80.0 ;
    weight_std = 1.4 ; % women: 80 +-1.4 ; men 91.1 +- 0.9
    rho=rho_female;
elseif PtAge >= 60 && ptsex == 0
    weight_mean = 88.3 ; % women: 75.5 +-1.2 ; men 88.3 +- 0.8
    weight_std = 0.8 ;
    rho=rho_male;
else 
    weight_mean = 75.5 ;
    weight_std = 1.2 ; % women: 75.5 +-1.2 ; men 88.3 +- 0.8
    rho=rho_female;
end


% ----------
% Height
% ----------
% height =  % https://www.cdc.gov/nchs/data/nhsr/nhsr122-508.pdf -> Mean Body Weight, Height, Waist Circumference, and Body Mass Index Among Adults: United States, 1999–2000 Through 2015–2016


if PtAge <= 39 && ptsex == 0
    height_mean = 176.1 ;  % women: 162.7 +-0.4 ; men 176.1 +- 0.3
    height_std =  0.3 ;
    rho=rho_male;
elseif PtAge <= 39 && ptsex == 1
    height_mean = 162.7 ;
    height_std = 0.4 ;
    rho=rho_female;
elseif PtAge >= 40 && PtAge <= 59 && ptsex == 0
    height_mean=175.8 ; % women: 162.1 +-0.4 ; men 175.8 +- 0.4
    height_std = 0.4 ;
    rho=rho_male;
elseif PtAge >= 40 && PtAge <= 59 && ptsex == 1
    height_mean= 162.1 ;  
    height_std = 0.4;
    rho=rho_female;
elseif PtAge >= 60 && ptsex == 0
    height_mean= 173.4 ; % women: 159.3 +-0.5 ; men 173.4 +- 0.5
    height_std = 0.5;
    rho=rho_male;
else 
    height_mean= 159.3 ; 
    height_std = 0.5 ;
    rho=rho_female;
end

SigmaDependant = [1, rho; 
                rho, 1];

Z_Dependent = mvnrnd([weight_mean height_mean], SigmaDependant, 1);
% WeightHeight(1) = Z_Dependent(1,1) + weight_std*randn(1,1);
% WeightHeight(2) = Z_Dependent(1,2) + height_std*randn(1,1);
% weight = WeightHeight(1) ;
% height = WeightHeight(2) ;
weight = Z_Dependent(1,1) + weight_std*randn(1,1);
height = Z_Dependent(1,2) + height_std*randn(1,1);


minimum_weight = 36; % 36 kg = 79.36 lbs
if weight < minimum_weight
    weight = minimum_weight ;
end

minimum_height = 147; % 147 cm = 4ft 10in -> legal definition of "short stature"/"dwarfism"
if height < minimum_height
    height = minimum_weight ;
end


% ------ comment out to randomize ----------
if StochasticRun==0
    weight = 89.7 ; % Times pt weight to have a wider range of weights
    height = 176 ; % women: 75.5 +-1.2 ; men 88.3 +- 0.8
end
% ------ comment out to randomize ----------

% ----------
% Body Surface Area and Body Mass Index (BMI) calculator
% ----------
BodySurfaceArea=0.007184 * (weight)^0.425 * (height)^0.725 ;
% Dubois Equation: Where BSA is represented in m2, W is weight in kg, and H is height in cm
BMI = (weight)/((height/cmtom)^2) ;

% --------------------------------------------------------------------
% Original jamal script:
% Calculated_blood_volume(1) = 6456 ; % Equal to Vtot(1) in Jamal's script 
% Original R script:
% Blood volume per kg weight (mL/kg) = 70
% Calculated_blood_volume(1) = 70*weight ; % Weight calculated above in the "define ATLS Hemorrhage section"

% CV modified:
% Reading around I found two methods that might be more accurate for
% calculating total blood volume
% https://www.ncbi.nlm.nih.gov/books/NBK526077/
% Nadler Equation [3] :
% Men: Blood Volume = (0.3669 × H^3) + (0.03219 × W) + 0.6041
% Women: Blood Volume = (0.3561 × H^3) + (0.03308 × W) +0.1833
% Lemmens-Bernstein-Brodsky Equation [4] :
% Blood Volume = 70/[sqrt(body mass index/22)]
% Supposedly Lemmens equation more accurate for higher BMI in pts without critical illness

if BMI > 30
    Initial_Blood_Volume = (70/(sqrt(BMI/22)))*weight ;
else 
    if ptsex == 0
        Initial_Blood_Volume = LtomL*((0.3669 * (height/cmtom)^3) + (0.03219 * weight) + 0.6041 );
    else
        Initial_Blood_Volume = LtomL*((0.3561 * (height/cmtom)^3) + (0.03308 * weight) + 0.1833 ) ;
    end
end
% --------------------------------------------------------------------

%  ---------------------------------------
%  ---- Correction to randomize SBP for ----
%  ---- pts with same height, weight -------
%  ---------------------------------------

% Jamal's initial volume for LVEDV = 120 ;
SBP_randomizer=round(0.025 * Initial_Blood_Volume * randn(1,1)) ; % randomize SBP based off ~2.5% Blood Volume
% ------- comment out to randomize -----------
if StochasticRun==0
    SBP_randomizer=0 ; 
end
% ------- comment out to randomize -----------
Initial_Blood_Volume = Initial_Blood_Volume + SBP_randomizer;


% -------------------------------
% Fibrinogen (mg/dL), INR, Platelets
% -------------------------------
Stochastic_Fibrinogen_level= 0.88*randn(1,1) + 2.93; % temp_Fibrinogen_level <- rnorm(1, 2.93, 0.88) #normal distribution, mean = 2.93, sd=0.88
Stochastic_INR=0.1*randn(1,1) + 1 ; % temp_INR <- rnorm(1, 1.0, 0.1) #normal distribution, mean = 1.0, sd=0.1
Stochastic_Adjusted_platelet_count = 61811*randn(1,1) + 239180 ; %temp_Adjusted_platelet_count <- rnorm(1, 239180, 61811) #normal distribution, mean = 239180, sd=61811

% ------ comment out to randomize ----------
if StochasticRun==0
    Stochastic_Fibrinogen_level = 2.93; % temp_Fibrinogen_level <- rnorm(1, 2.93, 0.88) #normal distribution, mean = 2.93, sd=0.88
    Stochastic_INR = 1 ; % temp_INR <- rnorm(1, 1.0, 0.1) #normal distribution, mean = 1.0, sd=0.1
    Stochastic_Adjusted_platelet_count = 239180 ; % temp_Adjusted_platelet_count <- rnorm(1, 239180, 61811) #normal distribution, mean = 239180, sd=61811
end
% ------ comment out to randomize ----------

% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% ----------------- ATLS class -------------------------------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------

% Using the ATLS Guidelines 10th edition, table 3-1 links to Mutschler, et
% al. 2013. Here Table 1 summarizes the ATLS 8th edition classification of
% hypovolemic shock.
%  Class I hemorrhage: Blood loss < 15% --> Pulse rate <100
%  Class II hemorrhage: Blood loss < 15-30% --> Pulse rate 100-120
%  Class III hemorrhage: Blood loss < 30-40% --> Pulse rate 120-140
%  Class IV hemorrhage: Blood loss > 40% --> Pulse rate >140

% Estimate the initial bleeding to define a "class" of hemorrhage. I don't
% think I want to use Table 2 here which incorporates HR.
% A critical reappraisal of the ATLS classification of hypovolaemic shock: Does it really reflect clinical reality?
% https://www.sciencedirect.com/science/article/pii/S0300957212003693?via%3Dihub
% (ie. ~29.7% ClsI, ~55.4% ClsII, ~10.4% ClsIII, ~4.6% ClsIV
% HRPercentile= [ repmat(60,1,297), repmat(100,1,554), repmat(120,1,104), repmat(140,1,46) ];

% Alternatively, Mutchsler, 2013:
% https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4057268/
% Seems like I would underestimate ATLS_class using the guideline table?
% Instead, based on shock index the percentile might be something like this:

% Alternatively I can use Table 2 just to estimate the % of each hemorrhage
% class (ie. ~62% ClsI, ~18% ClsII, ~6% ClsIII, ~2% ClsIV 
% HRPercentile= [ repmat(60,1,624), repmat(100,1,187), repmat(120,1,60), repmat(140,1,18) ];

% First: initialize matrix:
ATLS_class=0; % Define Starting ATLS hemorrhage class:
J_bleed_initial=0 ;
% R_bleed(1:duration)=0; %120; %calculated for 50 ml/min bleeding ((xbleed(min)/60)/(1/time step))= Pvein=10/Rbleed

% As per HR (critical repraisal reference...)
% ATLSPercentile= [ repmat(2,1,187), repmat(3,1,60), repmat(4,1,18) ];
% As per Shock Index (mutchsler 2013)....
% ATLSPercentile= [ repmat(2,1,554), repmat(3,1,104), repmat(4,1,46) ];
% Casey averaged the % of the 2 --->
% ----------------------------------
% ------ Class 2, 3, & 4 ----------
% ATLSPercentile= [ repmat(2,1,746), repmat(3,1,187), repmat(4,1,66) ];
% ----------------------------------
% ----------------------------------

% ----------------------------------
% ------ Only Class 3 & 4 ----------
ATLSPercentile= [ repmat(3,1,187), repmat(4,1,66) ];
% ----------------------------------
% ----------------------------------

ATLS_Index=randi([1,length(ATLSPercentile)],1);
ATLS_class=ATLSPercentile(ATLS_Index);

% ------- comment out to randomize -----------
if StochasticRun==0 && strcmp(resusstrategy(1),"ResusGDT")==0
    % ATLS_class = 2;
    % ATLS_class = 3;
    ATLS_class = 4;
elseif StochasticRun==0 && strcmp(resusstrategy(1),"ResusGDT")==1
    ATLS_class = 3 ;
end

% ATLS_class = 3;
ATLS_class = 4;

% ------- comment out to randomize -----------

% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% ---- Start of Possible Module: Arterial/Venous Bleeding & Blunt/Piercing ---------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------

% Possible Module to randomize Venous, Arterial, Mixed bleeding
% 0 = Venous ; 1 = Arterial ; 2 = Mixed Arterial/Venous
% BleedingLocation = randi(3,1,1)-1 ; 

% Possible Module to randomize Blunt vs. Piercing injury
% 0 = Blunt ; 1 = Piercing
% InjuryMechanism = randi(2,1,1)-1 ;

% Possible Module to randomize Blunt vs. Piercing injury
% 0 = No hidden Bleed ; 1 = Hidden Bleed
% HiddenBleed = randi(2,1,1)-1 ;

% Given:
% Class I mortality: 0.9 %
% Class II mortality: 1.3%
% Class III mortality: 22.6%
% Class IV mortality: 34.9%
% Idea is to set the % of hidden bleed cases such that if hidden bleed is
% present and no resuscitation is given, then patient will expire

% Data from: Parks, et al. 2020. Validating the ATLS Shock Classification for Predicting Death, Transfusion, or Urgent Intervention
% https://www.sciencedirect.com/science/article/pii/S0022480419305359?ref=pdf_download&fr=RR-2&rr=896d02b09a8902ac

HiddenBleedDuration=phaseTwo:surgical_hemostasis;

if ATLS_class == 1
    Percent_HiddenBleed = [ zeros(1,991), ones(1,9)] ;
    HiddenBleed_Index=randi([1,length(Percent_HiddenBleed)],1);
    Stochastic_HiddenBleed=Percent_HiddenBleed(HiddenBleed_Index);
elseif ATLS_class == 2
    Percent_HiddenBleed = [ zeros(1,987), ones(1,13)] ;
    HiddenBleed_Index=randi([1,length(Percent_HiddenBleed)],1);
    Stochastic_HiddenBleed=Percent_HiddenBleed(HiddenBleed_Index);
elseif ATLS_class == 3
    Percent_HiddenBleed = [ zeros(1,774), ones(1,226)] ;
    HiddenBleed_Index=randi([1,length(Percent_HiddenBleed)],1);
    Stochastic_HiddenBleed=Percent_HiddenBleed(HiddenBleed_Index);
else
    Percent_HiddenBleed = [ zeros(1,651), ones(1,349)] ;
    HiddenBleed_Index=randi([1,length(Percent_HiddenBleed)],1);
    Stochastic_HiddenBleed=Percent_HiddenBleed(HiddenBleed_Index);
end

% ------ comment out to randomize ----------
if StochasticRun==0
    Stochastic_HiddenBleed=0 ;
    % Stochastic_HiddenBleed=1 ;
end
% ------ comment out to randomize ----------


% --------------------------
% Bleeding location & injury mechanism
% --------------------------

% ------ comment out to randomize ----------
BleedingLocation=0 ;
InjuryMechanism=0 ;
% ------ comment out to randomize ----------


% --------------------------
% Endotheliopathy of Trauma
% --------------------------

% https://pubmed.ncbi.nlm.nih.gov/27779595/
% Sympathoadrenal activation and endotheliopathy are drivers of hypocoagulability and hyperfibrinolysis in trauma: A prospective observational study of 404 severely injured patients
% Sisse R Ostrowski, et al. (2017)

% Class III percent is adjusted based on sim. I could not find a reference
% for the amount per patient class

if ATLS_class == 1
    Percent_EndoOfTrauma = [ zeros(1,1000), ones(1,0)] ;
    EoT_Index=randi([1,length(Percent_EndoOfTrauma)],1);
    Stoch_Endothel_onoff=Percent_EndoOfTrauma(EoT_Index);
elseif ATLS_class == 2
    Percent_EndoOfTrauma = [ zeros(1,1000), ones(1,0)] ;
    EoT_Index=randi([1,length(Percent_EndoOfTrauma)],1);
    Stoch_Endothel_onoff=Percent_EndoOfTrauma(EoT_Index);
elseif ATLS_class == 3
    Percent_EndoOfTrauma = [ zeros(1,950), ones(1,50)] ;
    EoT_Index=randi([1,length(Percent_EndoOfTrauma)],1);
    Stoch_Endothel_onoff=Percent_EndoOfTrauma(EoT_Index);
else
    Percent_EndoOfTrauma = [ zeros(1,650), ones(1,350)] ;
    EoT_Index=randi([1,length(Percent_EndoOfTrauma)],1);
    Stoch_Endothel_onoff=Percent_EndoOfTrauma(EoT_Index);
end

% ------ comment out to randomize ----------
if StochasticRun==0
    Stoch_Endothel_onoff=0 ;
    % Stoch_Endothel_onoff=1 ;
end
% ------ comment out to randomize ----------


% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% ---- End of Possible Module: Arterial/Venous Bleeding & Blunt/Piercing ---------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------


% ------------------------------------
% ------------------------------------
% End of Randomize key parameters ----
% ------------------------------------
% ------------------------------------



% ------------------------------------
% ------------------------------------
%% ------ Interpolation Tables -------
% ------------------------------------
% ------------------------------------
% Impute Various parameters derived from experimental data/literature

% ######### Use linear imputation. That was used in Seheult et al., 2019 ##########

% ----------------------
% ----------------------
% Dilution curves for calculting Prothrombin Time or Platelet count:

Plasma_dilution_percent= [0,1.0,6.25,12.5,25,50,100];
PT_dilution_curve=[120,120,69.2,34.5,19.8,13.4,10.4] ;
PT = table(Plasma_dilution_percent,PT_dilution_curve,'VariableNames',{'Plasma_dilution_percent','PT_dilution_curve'}) ;
Grid_PT = griddedInterpolant(PT.Plasma_dilution_percent, PT.PT_dilution_curve, 'linear', 'none');

PT_dilution_curve= [120,69.2,34.5,19.8,13.4,10.4];
Plasma_dilution_percent=[1.0,6.25,12.5,25,50,100] ;
Dilution = table(PT_dilution_curve, Plasma_dilution_percent,'VariableNames',{'PT_dilution_curve','Plasma_dilution_percent'}) ;

PT_dilution_curve_asc = sort(PT_dilution_curve);
Plasma_dilution_curve_precent_desc =sort(Plasma_dilution_percent, 'descend') ;
Dilution_sort = table(PT_dilution_curve_asc, Plasma_dilution_curve_precent_desc,'VariableNames',{'PT_dilution_curve','Plasma_dilution_percent'}) ;
Grid_Dilution_sorted = griddedInterpolant(Dilution_sort.PT_dilution_curve, Dilution_sort.Plasma_dilution_percent, 'linear', 'none');

Percent_calculated_platelets= [0,10,20,30,40,50,60,70,80,90,100, 500];
Platelets_adjustment_factor=[7,21,32,43,52,60,69,77,83,91,100, 500] ;
Platelets = table(Percent_calculated_platelets,Platelets_adjustment_factor,'VariableNames',{'Percent_calculated_platelets','Platelets_adjustment_factor'}) ;
Grid_plts = griddedInterpolant(Platelets.Percent_calculated_platelets, Platelets.Platelets_adjustment_factor, 'linear', 'none');


% ----------------------
% ----------------------
% Hemostatic factor from:
% Hirschberg 2003_Minimizing_Dilutional_Coagulopathy

% ------ original ------
% TVR = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150] ; % Scale to Start SBP
% Hemostatic_factor_curve = [0, 0, 0, 0, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.6, 1.0, 1.0, 1.0, 1.0, 1.0 ] ;
% ------ original -------

% * We found that in some volume overloaded cases (SBP >150) the simulation
% would crash. Additional values added >150 for TVR
TVR = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150, 200, 300] ; % Scale to Start SBP
Hemostatic_factor_curve = [0, 0, 0, 0, 0.1, 0.1, 0.1, 0.1, 0.2, 0.3, 0.6, 0.8, 1.0, 1.1, 1.2, 1.3, 1.5, 1.7] ;
HemostaticFactor_table = table(TVR,Hemostatic_factor_curve,'VariableNames',{'TVR','Hemostatic_factor_curve'}) ;
Grid_HemostaticFactor = griddedInterpolant(HemostaticFactor_table.TVR, HemostaticFactor_table.Hemostatic_factor_curve, 'linear', 'none');
Hemostatic_factor(1:duration)=0 ;

% Hidden Bleed Hemostatic factor ----------------
% Second hemostatic factor added to account for patients with a hidden bleed
% i.e. someone who might be bleeding into their abdominal cavity but it might not change the SBP
% Hemostatic_factor_HiddenBleed_curve = [0, 0, 0, 0, 0.5, 0.7, 0.9, 0.9, 0.9, 0.9, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7 ] ;
% Scaled back - 9/21/26
% Hemostatic_factor_HiddenBleed_curve = [0, 0, 0, 0, 0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7 ] ;
% JNS 9/23/26
Hemostatic_factor_HiddenBleed_curve = [0, 0, 0, 0, 0.1, 0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7 ] ;

Hemostatic_factor_HiddenBleed_table = table(TVR,Hemostatic_factor_HiddenBleed_curve,'VariableNames',{'TVR','Hemostatic_factor_HiddenBleed_curve'}) ;
Grid_HF_hidbld = griddedInterpolant(Hemostatic_factor_HiddenBleed_table.TVR, Hemostatic_factor_HiddenBleed_table.Hemostatic_factor_HiddenBleed_curve, 'linear', 'none');
Hemostatic_factor_HiddenBleed(1:duration)=0 ;


SBP_binned_record(1:duration)=0 ;
INR_binned_record(1:duration)=0 ;
Fibrinogen_binned_record(1:duration)=0 ;
% --------------------------------------------------------
% --------------------------------------------------------


% --------------------------------------------------------
% CV & JS added a "momentum factor" to SBP ----------------
% * Idea is that there will be random fluctations in HR which leads to
% fluctuations in SBP, but this will "limit" these fluctuations so that if
% there is a large change in SBP, the next cycle will be reduced as
% physiologically you respond to limit large changes

ChangeInSBP_table = [-40, -25, -20, -15, -10, -5, 0, 5, 10, 15, 20, 25, 40] ; % Scale to Start SBP
Mometum_Factor_curve = [0.1, 0.4, 0.6, 0.8, 1.0, 1.0, 1.0, 1.0, 1.0, 0.8, 0.6, 0.4, 0.1] ;
MomentumFactor_table = table(ChangeInSBP_table,Mometum_Factor_curve,'VariableNames',{'ChangeInSBP','Mometum_Factor_curve'}) ;
Grid_MF = griddedInterpolant(MomentumFactor_table.ChangeInSBP, MomentumFactor_table.Mometum_Factor_curve, 'linear', 'none');
MomentumFactor(1:duration)=0;
RandomBleed(1:duration)=0;
% --------------------------------------------------------
% --------------------------------------------------------



% ----------------------------------------
% CV & JS added "ThirdSpacing" variable ----------------
% * Guyton, 1965 -> Interstitial Fluid Pressure: II. Pressure-Volume Curvesof Interstitial Space
% Figure 5B: change in fluid volume (%) vs. fluid interstital pressure (mmHg) (from dogs)  
% from https://www.ahajournals.org/doi/abs/10.1161/01.res.16.5.452
% * We used this variable to model "Third spacing" of fluid from the lungs to the ISF
% * As the % fluid volume (compared to the equilibration volume) increases,
% fluid pressure will increase and fluid will extravasate into the ISF
% * These values are derived from the plot
ChangeFluidVolume_Percent=[-36.76, -30.16, -24.39, -18.55, 0.08, ...
    16.41, 52.82, 97.98, 174.05, 251.05, 356.91, 492.42, ...
    621.24, 752.23, 875.88, 1029.09, 1170.12, 1310.45, 1448.52, ...
    1551.45, 1621.24, 1727.58, 1816.97, 1920.24 ];
FluidPressure = [-27.31, -22.85, -18.57, -13.32, -7.55, -4.33, -2.49, ...
    -1.13, -0.46, 0.06, 0.66, 1.35, 2.59, 3.84, 4.81, 7.05, ...
    9.56, 12.74, 17.03, 21.55, 24.70, 30.95, 36.16, 42.97];   
GuytonTable = table(FluidPressure,ChangeFluidVolume_Percent, 'VariableNames',{'FluidPressure', 'FluidVolume'}) ;
Grid_GuytonTable = griddedInterpolant(GuytonTable.FluidPressure, GuytonTable.FluidVolume, 'linear', 'none');

PercentVolChange(1:duration)=0;

% ----------------------
% ----------------------


% ------------------------------------------------
% ------ Change in HR w/ Bleeding-----------------
% ------------------------------------------------
% Modeling changes in Heart Rate is not trivial and to our knowledge HR as
% a function of cardiac output in trauma has not be reported.

% Using the ATLS Guidelines 10th edition, table 3-1 links to Mutschler, et
% al. 2013. Here Table 1 summarizes the ATLS 8th edition classification of
% hypovolemic shock.
%  Class I hemorrhage: Blood loss < 15% --> Pulse rate <100
%  Class II hemorrhage: Blood loss < 15-30% --> Pulse rate 100-120
%  Class III hemorrhage: Blood loss < 30-40% --> Pulse rate 120-140
%  Class IV hemorrhage: Blood loss > 40% --> Pulse rate >140

BloodLossPercent= [15 30 40]; 
PulseRate=[100 120 140] ;
ATLSHR = table(BloodLossPercent,PulseRate,'VariableNames',{'BloodLossPercent','PulseRate'}) ;
Grid_ATLSHR = griddedInterpolant(ATLSHR.BloodLossPercent, ATLSHR.PulseRate, 'linear', 'none');

% https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4057268/
% Found another paper by Mutschler, et al. 2013 -> The Shock Index
% Revisited. In this paper Table 2 -> 
% Patients classified by Shock Index: traditional vital signs presented at ED admission and at scene
% From That paper:

% https://www.sciencedirect.com/science/article/pii/S0300957211000608
% Vital signs and estimated blood loss in patients with major trauma: Testing the validity of the ATLS classification of hypovolaemic shock
% Median and interquartile range
%  Class I hemorrhage: Blood loss < 15% --> Pulse rate 82 (72-96)
%  Class II hemorrhage: Blood loss < 15-30% --> Pulse rate 85 (75-103)
%  Class III hemorrhage: Blood loss < 30-40% --> Pulse rate 87 (75-100)
%  Class IV hemorrhage: Blood loss > 40% --> Pulse rate 95 (80-114)

% ------------------------------------------------------------------
% ------ Changes in Lactate based on Oxygen consumption/delivery -----
% ------------------------------------------------------------------
% Values directly from paper
% DO2_lactate = [28.3248308302213, 40.1061311228897, 54.15172773763, 67.342310153915, 84.3779709568578, 96.0449379555467, 108.643969850808, 108.919861060193, 134.378903021754, 161.274567677232, 222.002945325073, 265.064343546693, 311.095921905389, 332.724798518638 ];
% lactate_yvalue = [ 11.34414696111, 8.72710014238253, 6.53865267037047, 5.55693905469164, 4.73089700996678, 4.35858064155895, 3.9203774533069, 3.33398475669338, 2.91811608364276, 2.51106954409671, 2.26728831067311, 2.34423071554203, 1.88257628632849, 2.24964404366398 ];
% lactate_yvalue = [ 11.3, 8.7, 6.5, 5.5, 4.7, 4.3, 3.9, 3.3, 2.9, 2.5, 2.3, 2.3, 1.9, 2.2, 2.2 ];
% DO2_VO2 = [28.0936787358715, 40.4839280943001, 55.0937346597652, 67.4839840181939, 84.8874997669838, 95.602517817974, 108.832868336513, 133.9041713011, 161.878545730211, 221.73202512847, 265.191104372627, 310.98158861141, 332.523472500979 ];
% VO2_yvalue = [28.1233261480175, 39.3167417858776, 46.2669018224574, 51.5853419557123, 60.8112874779541, 72.3090992226795, 67.5667907766673, 80.7289829512052, 72.2816643804298, 77.9593703050493, 80.774707688288, 84.8206937095826, 77.4524789339604 ];


% Rounded values for simplicity. Lactate of 1.9 rounded to 2.2 to allow for interpolation
DO2_lactate = [28, 40, 54, 67, 84, 96, 108, 109, 134, 161, 222, 265, 332, 1000, 2000 ];
lactate_yvalue = [ 11.3, 8.7, 6.5, 5.5, 4.7, 4.3, 3.9, 3.3, 2.9, 2.5, 2.3, 2.3, 2.2, 2.2, 2.2 ];
Lactate_table = table(DO2_lactate,lactate_yvalue,'VariableNames',{'DO2_lactate','lactate_yvalue'}) ;
Grid_lactate = griddedInterpolant(Lactate_table.DO2_lactate, Lactate_table.lactate_yvalue, 'linear', 'none');

DO2_VO2 = [28, 40, 55, 67, 85, 96, 109, 134, 162, 222, 265, 311, 333, 1000 ]; 
VO2_yvalue = [28.1, 39.3, 46.3, 51.6, 60.8, 72.3, 67.6, 80.7, 72.3, 78, 80.8, 84.8, 77.5, 81 ];
VO2_table = table(DO2_VO2,VO2_yvalue,'VariableNames',{'DO2_VO2','VO2_yvalue'}) ;
Grid_VO2 = griddedInterpolant(VO2_table.DO2_VO2, VO2_table.VO2_yvalue, 'linear', 'none');


% ------------------------------------
% ------------------------------------
% Endotheliopathy of trauma --------------
% ------------------------------------
% ------------------------------------
% We have received feedback to add a more sophistocated endothelial
% response that moves beyond conventional Starling like understanding
% To address this concern we are adding an "endotheliopathy" parameter that
% models capillary leakiness and which should increase the
% protein transfer/fluid transfer rate

% if endothelialopathy is "off" then don't change leakiness vs SBP
ChangeInSBP_table_off = [-40, 0, 40] ; % Scale to Start SBP
Endotheliopathy_curve_off = [1.0, 1.0, 1.0] ;
Endotheliopathy_table_off = table(ChangeInSBP_table_off, Endotheliopathy_curve_off,'VariableNames',{'ChangeInSBP_off','Endotheliopathy_curve_off'}) ;
Grid_EoT_off = griddedInterpolant(Endotheliopathy_table_off.ChangeInSBP_off, Endotheliopathy_table_off.Endotheliopathy_curve_off, 'linear', 'none');

ChangeInSBP_table_on = [-40, -25, -20, -15, -10, -5, 0, 5, 10, 15, 20, 25, 40] ; % Scale to Start SBP
Endotheliopathy_curve_on = [1.8, 1.6, 1.3, 1.1, 1.0, 1.0, 1.0, 1.0, 1.0, 1.1, 1.2, 1.3, 1.3] ;
Endotheliopathy_table_on = table(ChangeInSBP_table_on, Endotheliopathy_curve_on,'VariableNames',{'ChangeInSBP_on','Endotheliopathy_curve_on'}) ;
Grid_EoT_on = griddedInterpolant(Endotheliopathy_table_on.ChangeInSBP_on, Endotheliopathy_table_on.Endotheliopathy_curve_on, 'linear', 'none');

% Initialize:
EndoOfTrauma = zeros(1, duration);



% ---------- 9/19/26 ------------------
% ----- Hemostatic Control ------------
% ----------------------------------------

% =====================================================================
% PART 1: PARAMETER BLOCK (after SBP_binned_record / INR_binned_record etc.)
% =====================================================================
% Each table maps an ABSOLUTE lab value (fixed population reference, NOT
% per-patient baseline) to a competence sub-score in [0,1]; 1 = fully competent.
% Grid vectors must be strictly ascending. 'nearest' clamps out-of-range
% values instead of returning NaN.

% --- Thrombin arm: h_thr(INR) = [1+(1/2)^4] / [1+(INR/2)^4] ---
INR_multip = 1.0 / Stochastic_INR ; 
INR_tab     = INR_multip *[1.0,   1.25,  1.5,   2.0,   2.5,   3.0,   4.0,   5.0,   6.0,   8.0,    10.0,   13.2  ];
h_thr_curve = [1.000, 0.922, 0.807, 0.531, 0.309, 0.175, 0.063, 0.027, 0.013, 0.0041, 0.0017, 0.0006];

% --- Thrombin arm: h_thr(INR) = [1+(1/3)^4] / [1+(INR/3)^4],  INR* = 3.0, p = 4 ---


% Alternative closed form thrombin equation from a Hill type sigmoid INR:
% [1+(1/INR*)^p] / [1+(INR/INR*)^p]
% h_thr(INR) = H_raw(INR) / H_raw(1) = [1 + (1/INR*)^p] / [1 + (INR/INR*)^p]

% --- Clot strength arm, fibrinogen (g/L), normalized to Fg_ref = 2.93 ---
Fib_multip = 2.93 / Stochastic_Fibrinogen_level ; 
Fib_tab     = Fib_multip * [0,   0.5,   0.8,   1.0,   1.2,   1.5,   2.0,   2.5,   2.93 ];
f_Fg_curve  = [0,   0.223, 0.436, 0.558, 0.659, 0.773, 0.893, 0.963, 1.000];   % K_F = 1.0, a = 2
% Hiippala ST, Myllylä GJ, Vahtera EM. Hemostatic factors and replacement of major blood loss with plasma-poor red cell concentrates. Anesth Analg. 1995;81(2):360–365. doi:10.1097/00000539-199508000-00026


% --- Clot strength arm, platelets (/uL), normalized to PLT_ref = 239180 ---
Plt_multip = 239180 / Stochastic_Adjusted_platelet_count ; 
Plt_tab     = Plt_multip * 1e3 * [0, 25, 50, 80, 100, 150, 200, 239.18];
g_Plt_curve = [0,       0.209,  0.522, 0.751, 0.835,  0.939,  0.982,  1.000 ];

Grid_INR_Comp = griddedInterpolant(INR_tab, h_thr_curve, 'linear', 'nearest');
Grid_Fib_Comp = griddedInterpolant(Fib_tab, f_Fg_curve,  'linear', 'nearest');
Grid_Plt_Comp = griddedInterpolant(Plt_tab, g_Plt_curve, 'linear', 'nearest');


% Weights within the mechanical arm (FIBTEM ~ 20-25% of EXTEM MCF)
% Clot strength from F: fibrinogen; P: platelets
Hcomp_wF = 0.30 ;
% Hcomp_wP = 0.70 ;
Hcomp_wP = 1.0 - Hcomp_wF ;
% Clot strength is a weighted average of the two sub-scores:
% H_mech = wF·f_Fg + wP·g_Plt = 0.30·f_Fg + 0.70·g_Plt
% Can theoretically make this stochastic -> wP sweep from 0.5 to 0.85?

% max_coag_clamp = 0.5;
max_coag_clamp = 0.1;

% Per-cycle records (diagnostics)
Platelet_binned_record(1:duration) = 0 ;
% thrombin arm compentnt (higher INR lowers)
h_thr_record(1:duration) = 1 ;
% fibrinogen competence (f = function that maps Fg/fibrinogen)
f_Fg_record(1:duration)  = 1 ;
% g_Plt is the platelet competence. Plt means platelets, and g is the function name
g_Plt_record(1:duration) = 1 ;
% H is the overall hemostatic competence, h_thr × (wF·f_Fg + wP·g_Plt). 
% H stands for hemostatic and comp for competence.
H_comp_record(1:duration)= 1 ;

Coag_mult_record(1:duration) = 1;



% ----------------------------------------
% ----- Hemostatic Control ------------
% ----------------------------------------


% ------------------------------------------------------------------
% ------------------------------------------------------------------
% ------------------------------------------------------------------

% End_interpolation_module = toc ;

% ------------------------------------
% ------------------------------------
% ------ End of Interpolation tables ------
% ------------------------------------
% ------------------------------------



% -------------------------------------------------------------------
% -------------------------------------------------------------------
%% ------ Pulse Blood Tables (Define 0/1 for giving Blood product) ------
% -------------------------------------------------------------------
% -------------------------------------------------------------------

% * First Load function for defining the pulse_blood_expanded table 

% ---------------------------------------------
% comment out if not running multiple Variables -------
% ---------------------------------------------
% * It became a pain to run the same patient 2x (i.e. hidden bleed off,
% then run hidden bleed on). I created a "Multivariable" variable to create
% a loop so that you can run a single patient 2x with a condition off/on

for MultiVariable = 0:1 % 0 = Off; 1 = ON
% for MultiVariable = 1
% for MultiVariable = 0
    
% GDT_WB_CCT_preED = MultiVariable;
Stochastic_HiddenBleed = MultiVariable ;
% Stoch_Endothel_onoff = MultiVariable;

% ---------------------------------------------
% comment out if not running multiple Variables -------
% ---------------------------------------------

    for resus_cycle = 1:NumberOfProtocols
    % for resus_cycle = 2:NumberOfProtocols

        ResusPlan = resusstrategy(resus_cycle) ;
        
        % Speed up calculations by saving result of "Are we doing GDT or CCT module?"
        CCTmodule = strcmp(ResusPlan,'ResusCCT_') ; % 0 = "No", 1 = "Yes"
        WB_module = strcmp(ResusPlan,'ResusWB_') ; % 0 = "No", 1 = "Yes"
        GDTmodule = strcmp(ResusPlan,'ResusGDT') ; % 0 = "No", 1 = "Yes"
        CustomModule = strcmp(ResusPlan, 'Resus_Custom'); % 0 = "No", 1 = "Yes" 
        PAMPerModule = strcmp(ResusPlan, 'ResusPAMPer'); % 0 = "No", 1 = "Yes" 

% ----------------------------------------
% ----------------------------------------

        if CCTmodule == 1 || WB_module == 1
            if ATLS_class == 1 
                WB_total_transfused=0;
                number_of_MTPs=0;
                rbc_in_MTP=0;
                plasma_in_MTP=0;
                platlets_in_MTP=0;
            elseif ATLS_class == 2
                WB_total_transfused=0;
                number_of_MTPs=1;
                rbc_in_MTP=2;
                plasma_in_MTP=0;
                platlets_in_MTP=0;
            elseif ATLS_class == 3
                TotalProductsTransfused=6;
                WB_total_transfused=6;
                number_of_MTPs=1;
                rbc_in_MTP=6;
                plasma_in_MTP=6;
                platlets_in_MTP=1;
            else % (Class 4)
                TotalProductsTransfused = 12;
                WB_total_transfused=12;
                number_of_MTPs=2;
                rbc_in_MTP=6;
                plasma_in_MTP=6;
                platlets_in_MTP=1;
            end
        end
% ----------------------------------------
% ----------------------------------------


if  CCTmodule == 1 % --------Conventional Component Therapy (CCT) ----------
    CCT_pulse =  ResusCCT(...
        equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
        phaseFourB, phaseFive, phaseSix, duration, sectomin, ...
        wb_numProdPreHosp, rbc_PreHosp, plasma_PreHosp, ... % 0 or 1 -> 1 if WB given by EMS
        WB_total_transfused, ...
        number_of_MTPs, rbc_in_MTP, plasma_in_MTP, platlets_in_MTP, ...
        mlper_rbc, mlper_plasma, mlper_plt, ...
        WB_Prehosp_flowspeed, RBCPlasma_Prehosp_flowspeed, ...
        ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag) ;

    pulse_blood_expanded = CCT_pulse.pulse_blood_expanded;
    give_MTP = CCT_pulse.give_MTP;

elseif WB_module == 1
    pulse_blood_expanded =  ResusWB(...
        equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
        phaseFourB, phaseFive, phaseSix, duration, sectomin, ...
        wb_numProdPreHosp, rbc_PreHosp, plasma_PreHosp, ... % 0 or 1 -> 1 if WB given by EMS
        WB_total_transfused, ...
        number_of_MTPs, rbc_in_MTP, plasma_in_MTP, platlets_in_MTP, ...
        mlper_rbc, mlper_plasma, mlper_plt, ...
        WB_Prehosp_flowspeed, RBCPlasma_Prehosp_flowspeed, ...
        ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag).pulse_blood_expanded ;
        
    give_MTP(1:duration) = 0;

elseif CustomModule == 1
    Custom_pulse =  Resus_PickProdNum_d7(equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
        phaseFourB, phaseFive, phaseSix, duration, sectomin, ...
        wb_numProdPreHosp, rbc_PreHosp, plasma_PreHosp, ... % 0 or 1 -> 1 if WB given by EMS
        WB_total_transfused, ...
        number_of_MTPs, rbc_in_MTP, plasma_in_MTP, platlets_in_MTP, ...
        mlper_rbc, mlper_plasma, mlper_plt, ...
        WB_Prehosp_flowspeed, RBCPlasma_Prehosp_flowspeed, ...
        ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag) ;

    pulse_blood_expanded = Custom_pulse.pulse_blood_expanded;
    give_MTP = Custom_pulse.give_MTP;

elseif GDTmodule == 1

    % For the GDT module # of MTPs should be 0 for now (idea that you give
    % MTPs after you start the GDT module. Could be changed but i was
    % forgetting to change this as i worked through GDT module.
    number_of_MTPs = 0 ; % --------------------

    % ------ Uncomment for Goal Directed Therapy (GDT) ----------
    pulse_blood_expanded =  ResusGDT_d3(equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
        phaseFourB, phaseFive, phaseSix, ...
        wb_numProdPreHosp, rbc_PreHosp, plasma_PreHosp, ...
        WB_total_transfused, GDT_WB_CCT_preED, ...
        number_of_MTPs, rbc_in_MTP, plasma_in_MTP, platlets_in_MTP, ...
        mlper_WB, mlper_rbc, mlper_plasma, mlper_plt, ...
        WB_Prehosp_flowspeed, RBCPlasma_Prehosp_flowspeed, ...
        ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag, ...
        duration, sectomin).pulse_blood_expanded ;


elseif PAMPerModule == 1

    % The idea is that first in the prehospital setting you aren't giving anything without assessing the patient. But then 
    % see PAMPermodule later where you would assess and given RBC/Plasma/Crystalloid

    number_of_MTPs = 0 ; % --------------------

    pulse_blood_expanded = NaN(duration,4);
    pulse_blood_expanded(1:phaseFourB,1:4) = 0;

    % -------------------------------------------------------------------
    % Rough approximation from Table S16 -> Transfer vs. Scene patients had a difference in RBC utilization.
    % 
    % First: I want to account for some of the other inclusion criteria for
    % recieving RBC that we aren't measuring (ex. mental status changes)
    % Second: I want to account for the increased chance that some patients
    % receive at least 1 unit of RBC from being transferred from other ED
    InterfacilityTransport_giveRBC = rand(1) ;

    if TransferVsScene == 0 % Transfer Patient
        InterfacilityTransport_giveRBC = InterfacilityTransport_giveRBC > 0.54 ;
    else % Scene patient
        InterfacilityTransport_giveRBC = InterfacilityTransport_giveRBC > 0.38 ;
    end


    % But at the same time not every patient seemed to have received a RBC
    % even if they qualify. They may still have received crystalloid bolus even
    % if they don't get RBC
    %  I want this to change every time we give a new RBC. I set index to 5
    %  cause we should never give more then 5 RBC units prehospital
    ScenePatients_giveRBCvsCrystalloid = rand(1,5);
    if TransferVsScene == 0 % Transfer Patient
        ScenePatients_giveRBCvsCrystalloid = ScenePatients_giveRBCvsCrystalloid <= 0.54 ; % 0 = giveRBC, 1 = give Crystalloid
    else
        ScenePatients_giveRBCvsCrystalloid = ScenePatients_giveRBCvsCrystalloid <= 0.38 ; % 0 = giveRBC, 1 = give Crystalloid
    end



    % Reading through the methods, the actual results for the PAMPer trial
    % were 89.1% of patients received 2 units of plasma,
    % 9.1% received 1 unit of plasma
    % 1.7% received 0 units of plasma
    ProbabilityGivingPlasma = [repmat(2,1,891), ones(1,91), zeros(0,17) ];
    GivePlasmaIndex=randi([1,length(ProbabilityGivingPlasma)],1);
    UnitsOfPlasma = ProbabilityGivingPlasma(GivePlasmaIndex);

    % 0 = Control arm (crystalloid + RBC first)
    % 1 = Plasma Arm (2 units plasma before crystalloid/RBC)
    ControlVsPlasma = resus_cycle - 1;
    % ControlVsPlasma = 0; 
    % ControlVsPlasma = 1; 

    RBC_inclusion(1:duration)=0;
    PAMPer_Criteria(1:duration)=0;

    end_crystalloid_infusion=0;
    end_RBC_infusion=0;
    end_plasma_infusion=0;

    active_Plasma_transfusion = 0;
    active_RBC_transfusion = 0;
    active_Crystalloid_infusion = 0;

else
     "No resuscitation given"
     break
end

give_MTP(1:duration) = 0;
give_crystalloid(1:duration)=0;

%CV: for GDT modules this gives NaNs for all cycles > phaseFourB
give_rbc = pulse_blood_expanded(1:duration,1);
give_plasma = pulse_blood_expanded(1:duration,2);
give_platelet = pulse_blood_expanded(1:duration,3);
give_wb = pulse_blood_expanded(1:duration,4);
MTPpulse = give_MTP;


% End of defined pulse_blood_expanded table -------------------------------

% Functions to randomly set RBC parameters are included in
% the main script. In matlab these are all defined in a separate module for now. 
% The functions are: 
% * pick_rbc.m
% * pick_plasma.m
% * pick_plt.m
% * pick_wb.m

% End_pulseblood_module = toc ;


% -------------------------------------------------------------------
% -------------------------------------------------------------------
%% Blood Product Module (Create Matrix of stochastically chosen Blood Products)
% -------------------------------------------------------------------
% -------------------------------------------------------------------

% Simulate X Number of blood products and preload them into a table
% in order to speed up the code. During the initial runs of the code when
% functions pick_wb, pick_rbc, pick_platelets, pick_plasma were called
% during each cycle, the speed of the code was slower
%
% In this module preload X number of blood products and adjust code as necessary

numBloodProducts = 30; % number of blood products to preload (highest resuscitation strategy i tested was ~22 units, so 30 was enough...)
WBmatrix(11,1:numBloodProducts)=0;
RBCmatrix(6,1:numBloodProducts)=0;
Plateletmatrix(5,1:numBloodProducts)=0;
Plasmamatrix(8,1:numBloodProducts)=0;
Cryomatrix(7,1:numBloodProducts)=0;

% Additional Products to add in the future?
% Crystalloid_matrix(2,1:numBloodProducts)=0;
% crystalloid_tmp=pick_crystalloid(i);
% Crystalloid_matrix(1,i) = crystalloid_tmp.productnumber ; 
% Crystalloid_matrix(2,i) = crystalloid_tmp.volume ; 
% Reliability of Marked Scales on Intravenous Fluid Plastic Bags.
% https://europepmc.org/article/med/36536546
% Volume among crystalloid bags varies up to 200ml. Would likely want to
% include this in v2.0


for i=1:numBloodProducts     
  WBmatrix_tmp=pick_wb(i);
  WBmatrix(1,i) = WBmatrix_tmp.productnumber; 
  WBmatrix(2,i) = WBmatrix_tmp.wb_rbc; 
  WBmatrix(3,i) = WBmatrix_tmp.wb_hb; 
  WBmatrix(4,i) = WBmatrix_tmp.wb_plasma; 
  WBmatrix(5,i) = WBmatrix_tmp.wb_cpd; 
  WBmatrix(6,i) = WBmatrix_tmp.wb_fibrinogen; 
  WBmatrix(7,i) = WBmatrix_tmp.wb_plt; 
  WBmatrix(8,i) = WBmatrix_tmp.wb_inr; 
  WBmatrix(9,i) = WBmatrix_tmp.wb_pt; 
  WBmatrix(10,i) = WBmatrix_tmp.wb_Dilution; 
  WBmatrix(11,i) = WBmatrix_tmp.protein_concentration ;

  RBCmatrix_tmp=pick_rbc(i);
  RBCmatrix(1,i) = RBCmatrix_tmp.productnumber ; 
  RBCmatrix(2,i) = RBCmatrix_tmp.rbc_volume ; 
  RBCmatrix(3,i) = RBCmatrix_tmp.rbc_hb ; 
  RBCmatrix(4,i) = RBCmatrix_tmp.rbc_plasma ; 
  RBCmatrix(5,i) = RBCmatrix_tmp.rbc_cpd ; 
  RBCmatrix(6,i) = RBCmatrix_tmp.rbc_plasma_protein_concentration ;

  Plateletmatrix_tmp=pick_plt(i);
  Plateletmatrix(1,i) = Plateletmatrix_tmp.productnumber ; 
  Plateletmatrix(2,i) = Plateletmatrix_tmp.plt_volume ; 
  Plateletmatrix(3,i) = Plateletmatrix_tmp.plt_count ; 
  Plateletmatrix(4,i) = Plateletmatrix_tmp.plt_cpd ; 
  Plateletmatrix(5,i) = Plateletmatrix_tmp.protein_concentration ; 

  Plasmamatrix_tmp=pick_plasma(i);
  Plasmamatrix(1,i) = Plasmamatrix_tmp.productnumber ; 
  Plasmamatrix(2,i) = Plasmamatrix_tmp.plasma_volume ; 
  Plasmamatrix(3,i) = Plasmamatrix_tmp.plasma_fibrinogen ; 
  Plasmamatrix(4,i) = Plasmamatrix_tmp.plasma_inr ; 
  Plasmamatrix(5,i) = Plasmamatrix_tmp.plasma_pt ; 
  Plasmamatrix(6,i) = Plasmamatrix_tmp.plasma_Dilution ; 
  Plasmamatrix(7,i) = Plasmamatrix_tmp.plasma_cpd ; 
  Plasmamatrix(8,i) = Plasmamatrix_tmp.protein_concentration ;

  cryomatrix_tmp=pick_cryoprecipitate(i);
  Cryomatrix(1,i) = cryomatrix_tmp.productnumber ; 
  Cryomatrix(2,i) = cryomatrix_tmp.volume ; 
  Cryomatrix(3,i) = cryomatrix_tmp.fibrinogen ; 
  Cryomatrix(4,i) = cryomatrix_tmp.pt ; 
  Cryomatrix(5,i) = cryomatrix_tmp.Dilution ; 
  Cryomatrix(6,i) = cryomatrix_tmp.cpd ; 
  Cryomatrix(7,i) = cryomatrix_tmp.protein_concentration ;
end

% Counters used to track blood product number
tmp_rbc=1; tmp_plasma=1; tmp_plt=1; tmp_wb=1;

% Define matrix of "product" number. i.e. matrix = 1 for product #1, matrix = 2 for product #2
rbcprodnum(6,1:duration)=0;
plasprodnum(8,1:duration)=0;
pltprodnum(5,1:duration)=0;
wbprodnum(11,1:duration)=0;

% for loop to find the time points at which a blood product is given. ex:
% rb1 = 1 cycle before product given
% rb2 = cycle at which product given
% when condition is met, product counter increases by 1 (use product number+1)

for tmp_cycle=2:duration
        
    rb1 = pulse_blood_expanded(tmp_cycle-1,1) ;
    rb2 = pulse_blood_expanded(tmp_cycle,1) ;
    plas1 = pulse_blood_expanded(tmp_cycle-1,2) ;
    plas2 = pulse_blood_expanded(tmp_cycle,2) ;
    plt1 = pulse_blood_expanded(tmp_cycle-1,3) ;
    plt2 = pulse_blood_expanded(tmp_cycle,3) ;
    wb1 = pulse_blood_expanded(tmp_cycle-1,4) ;
    wb2 = pulse_blood_expanded(tmp_cycle,4) ; 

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
   
    % create a "pulse blood table" which incorporates stochastic blood
    % products. Time of product (as 0 or 1) * chracteristics of product (RBC matrix)
    rbcprodnum(:,tmp_cycle) = pulse_blood_expanded(tmp_cycle,1) * RBCmatrix(:,tmp_rbc) ;
    plasprodnum(:,tmp_cycle) = pulse_blood_expanded(tmp_cycle,2) * Plasmamatrix(:,tmp_plasma) ;
    pltprodnum(:,tmp_cycle) = pulse_blood_expanded(tmp_cycle,3) * Plateletmatrix(:,tmp_plt) ;
    wbprodnum(:,tmp_cycle) = pulse_blood_expanded(tmp_cycle,4) * WBmatrix(:,tmp_wb) ;
end

% ------------------------------------------------
% ------- comment out for resuscitation (uncomment = no Resuscitation) -----------
% no resuscitation
% pulse_blood_expanded(1:duration,:)      = 0 ;
% rbcprodnum(:,1:duration)                = 0 ;
% plasprodnum(:,1:duration)               = 0 ;
% pltprodnum(:,1:duration)                = 0 ;
% wbprodnum(:,1:duration)                 = 0 ;
% crystalloid_prehosp                     = 0 ;
% ------------------------------------------------
% ------------------------------------------------

% End_bloodproduct_module = toc ;


% ----------------------------------------------------------------
% ----------------------------------------------------------------
%% -------- Initialize parameters module -------------------------
% ----------------------------------------------------------------
% ----------------------------------------------------------------

% Initialize Variables that are randomized (Stochastic variables)

HR(1:duration+1)=0; % initialize HR
HR(1:equilibrationA)=80; % For equilibration
HR(equilibrationA:equilibrationB) = Stochastic_HR;
HR_resting = Stochastic_HR ; % Set the "resting" HR

Hct(1:equilibrationC)=Stochastic_Hct;

PAMPer_Coagulopathy=0;

HiddenBleed(1:duration)=0;
HiddenBleed(HiddenBleedDuration)=Stochastic_HiddenBleed;

Fibrinogen_level(1:N)=0;
INR(1:N)=0;
Adjusted_platelet_count(1:N)=0;
Fibrinogen_level(1)= Stochastic_Fibrinogen_level; % temp_Fibrinogen_level <- rnorm(1, 2.93, 0.88) #normal distribution, mean = 2.93, sd=0.88
INR(1) = Stochastic_INR ; % temp_INR <- rnorm(1, 1.0, 0.1) #normal distribution, mean = 1.0, sd=0.1
Adjusted_platelet_count(1) = Stochastic_Adjusted_platelet_count ; %temp_Adjusted_platelet_count <- rnorm(1, 239180, 61811) #normal distribution, mean = 239180, sd=61811

Calculated_blood_volume(1:N)=0; % Calculated as Vpl + RBCF
Calculated_blood_volume(1) = Initial_Blood_Volume;


% -------------------------------------------------------------------------
% ---- Allocate size of key parameters used in parts of the script --------
% -------------------------------------------------------------------------
% * Here this is mostly for the differential equations/"dt" variable

% Variable to track if systole/diastole
SystoleDiastole(1:3000)=1 ;
% Diastole=0 ; Systole = 1 

Prehospital_crystalloid_rate(1:duration)=0;
ER_crystalloid_rate(1:duration)=0;
OR_crystalloid_rate(1:duration)=0;
Prehospital_CPD_rate_infused(1:duration)=0;
Prehospital_AS_rate_infused(1:duration)=0;
ER_CPD_rate_infused(1:duration)=0;
OR_CPD_rate_infused(1:duration)=0;
ER_AS_rate_infused(1:duration)=0;
OR_AS_rate_infused(1:duration)=0;

RBC_loss_rate(1:N)=0;
RBC_transfusion_rate(1:duration)=0;
RBC_transfusion_rate_dt(1:N)=0;

Plasma_compartment(1:N)=0;
Plasma_transfusion_rate(1:duration)=0;
Plasma_transfusion_rate_dt(1:N)=0;
Plasma_loss_rate(1:N)=0;

Total_water_loss(1:N)=0;
Total_RBC_loss(1:N)=0;
Total_plasma_loss(1:N)=0;

Fibrinogen_gain_dt(1:N)=0;
Fibrinogen_pool(1:N)=0;
Fibrinogen_gain(1:N)=0;
Fibrinogen_loss(1:N)=0;
Fibrinogen_dilution_volume(1:N)=0;

Total_CPD_loss(1:N)=0; % CPD = citrate-phosphate-dextrose
CPD_rate_calculator_infused_dt(1:N)=0;
AS_rate_calculator_infused_dt(1:N)=0; % AS = additive solution
CPDAS_loss_rate(1:N)=0;
Plasma_dilution_percent_dt(1:N)=0;
PT_dilution_curve_dt(1:N)=0 ;
Total_inert_fluid_transfused(1:N)=0;
Platelet_transfusion_rate(1:duration)=0;

Platelets_pool(1:N)=0;
Platelets_gain(1:N)=0;
Platelets_loss(1:N)=0;
Uncorrected_platelets_count(1:N)=0;

TBW(1:N)=0;
ICF(1:N)=0;
RBCF(1:N)=0; % RBCF = Red blood cell compartment volume
NRBCF(1:N)=0;
ECF(1:N)=0;
RBCF_loss(1:N)=0;

Osmolarity(1:N)=0;
Plasma_Osmolarity(1:N)=0;
ECF_Osmolarity(1:N)=0;
ICF_Osmolarity(1:N)=0;
ISF_Osmolarity(1:N)=0;
RBCF_Osmolarity(1:N)=0;
TBW_Osmoles(1:N)=0;
ICF_Osmoles(1:N)=0;
ECF_Osmoles(1:N)=0;
Plasma_Osmoles(1:N)=0;
ISF_Osmoles(1:N)=0;
RBCF_Osmoles(1:N)=0;
Plasma_Dextrose_Osmoles(1:N)=0;
ISF_Dextrose_Osmoles(1:N)=0;
Osmoles_difference(1:N)=0;
Osmoles_change(1:N)=0;
NRBCF_Osmoles(1:N)=0;
NRBCF_Osmolarity(1:N)=0;
Plasma_Dextrose_Osmoles_Metabolized(1:N)=0;

Crystalloid_infusion_rate_dt(1:N)=0;

Total_blood_loss(1:N)=0;
Total_vol_transfused(1:N)=0;
NFR(1:N)=0;

Hb_pool(1:N)=0;
Hb_gain(1:duration)=0;
Hb_loss(1:N)=0;
Hb_level(1:N)=0;

Colloid_compartment(1:N)=0;
Colloid_loss_rate(1:N)=0;

Vpl(1:N)=0 ; % ml
V_I(1:N)= 0 ; % volume of interstitum ("ISF" in Seheult 2019 script)
ISF_P(1:N)=0; % Interstitial Fluid Pressure
J_lymph(1:N)=0; % Flow through lymphatic system -> modified "ISF_LymphFlow" in Seheult 2019 script
% Total lymph per day ~1.5-2.5L
% (https://pmc.ncbi.nlm.nih.gov/articles/PMC9542037/#:~:text=Lymph%20flows%20into%20and%20through,L%20of%20lymph%20per%20day.)
% "Lymph flows into and through lymphatic vessels, which arise in the interstitial space and debouche into the thoracic duct, a 38–45 cm long structure with an average diameter of 5 mm, typically carrying 1.5–2.5 L of lymph per day."
% 2L/day = ~ 0.0231 ml/sec

Pprot_pl(1:N)=0; 

Pprot_pl_art(1:N)= 0 ; % plasma oncotic pressure @ arterial end
Pprot_pl_vein(1:N)= 0 ; % plasma oncotic pressure @ venous end
% Pprot_pl_art(1:N)=14;
% Pprot_pl_vein(1:N)=18;
Pprot_pl_art(1:N)=28;
Pprot_pl_vein(1:N)=21;

Pprot_I(1:N)=0; 

J_res(1:N)=0 ;
Pbnch_tot(1:N)=0;
J_bleed(1:N)=0;

% Separate volume/plasma received from WB unit vs. CCT units (in case patient receives both simultaneously) 
Plasma_dilution_WB  = 0;
Plasma_dilution_CCT = 0;
Hb_CCT              = 0;
Hb_WB               = 0;
Plasma_FlowRate_CCT = 0;
Plasma_FlowRate_WB  = 0;
FlowRate_frmPlasma_inPlasma_unit    = 0 ;
FlowRate_frmPlasma_inRBC_unit       = 0 ;
FlowRate_frmPlasma_inPLT_unit       = 0 ;
RBC_transfusion_CCT                 = 0 ;
RBC_transfusion_WB                  = 0 ;
Prehospital_CCT_CPD                 = 0 ;
Prehospital_WB_CPD                  = 0 ;
ER_CCT_CPD                          = 0 ;
ER_WB_CPD                           = 0 ;
OR_CCT_CPD                          = 0 ;
OR_WB_CPD                           = 0 ;

% Initialize matrix for Cardiac Output Calculation
 COmin_tmp = 1:1:MinuteTime;
 HRfluctuation = 1:0.5:MinuteTime ; % Fluctuate HR every 30 seconds
 tensec = (1:(sectomin/6):(duration) ) -1;
 thirtysec = (1:(sectomin/2):(duration) ) -1;
 mintimer = (1:(sectomin):(duration) ) -1;

% ----------------------------------
% End_vecinitialization_module = toc ;
% ----------------------------------

% ------------------------------------------------------
% ------------------------------------------------------
% --------- End of key parameters allocation -----------
% ------------------------------------------------------
% ------------------------------------------------------


%% Define Initial value for key parameters

% ------------------------------------------------------------
% ------------------------------------------------------------
% -------- Define t=1 for key parameters used in script --------
% ------------------------------------------------------------
% ------------------------------------------------------------

dt = 1/N ; % units: 1 sec / N iterations = sec/iterations
secperbeat = sectomin/HR(1) ; % units: 60sec/min * (1min/80 beat) = 60/80 sec/beat

SecPerBeatPerCycle(1:duration)=0 ;
SecPerBeatPerCycle(1:equilibrationA) = secperbeat * dt ; % units: 60/80 sec/beat * 1/N sec/iterations = sec^2*beat^-1*iteration^-1

% --------------------------
% -----TBW ADJUSMENT--------
% --------------------------

% CV: 8/13/23 ----
% I realized that when we have a high weight the TBW also keeps climbing...
% (even if calculated blood volume is approx in the right range ~6L)

% Original R script:
% TBW(1)=0.6*weight*1000 ;

% https://www.omnicalculator.com/health/body-water
% This had a series of calculators but i couldn't access the paper. will
% submit a library request
% For males:
% TBW = 2.447 - 0.09156 × A + 0.1074 × H + 0.3362 × W
% For females:
% TBW = -2.097 + 0.1069 × H + 0.2466 × W

% if BMI > 30
%     if ptsex == 0
%         TBW(1)=0.47*weight*1000 ;
%     else
%         TBW(1)=0.45*weight*1000 ;
%     end
% else 
    % if ptsex == 0
    %     TBW(1)=LtomL*(2.447 - 0.09156*PtAge + 0.1074*height + 0.3362*weight);
    % else
    %     TBW(1)=LtomL*(-2.097 + 0.1069*height + 0.2466*weight) ;
    % end
% end

% Alternative using the Hume formula:
    if ptsex == 0
        TBW(1)=LtomL*(0.194786*height + 0.296785*weight - 14.012934);
    else
        TBW(1)=LtomL*(0.344546*height + 0.183809*weight - 35.270121) ;
    end

% CV: 8/13/23 ----



%  ---------------------------------------
%  ---- Correction to randomize SBP for ----
%  ---- pts with same height, weight -------
%  -------  --------------------------------

%   Initial_blood_volume = Calculated_blood_volume(1) ; 
  RBC_loss_rate(1)=0 ;
  
%   Plasma_compartment(1) = 70*weight*(1-Hct(1)) ; % Jansen 2019 had Hct/100 -> our Hct is a decimal not % so i deleted the 100
  Plasma_compartment(1) = Initial_Blood_Volume*(1-Hct(1)) ; % Jansen 2019 had Hct/100 -> our Hct is a decimal not % so i deleted the 100

  Total_water_loss(1)=0 ;
  Total_RBC_loss(1)=0 ;
  Total_plasma_loss(1)=0 ;

  % PT_dilution_curve_dt(1) = (INR(1)^(1/1.07))*10.8 ;

  % Casey modified 6-28-24 --------
  Plasma_dilution_percent_dt(1) = ((Plasma_compartment(1))/(Vpl(1)))*100 ;
  % PT_dilution_curve_dt(1) = interp1(PT.Plasma_dilution_percent, PT.PT_dilution_curve, Plasma_dilution_percent_dt(1), "linear") ;
  % PT_dilution_curve_dt(1) = Grid_Dilution_sorted(Plasma_dilution_percent_dt(1)); % Gridded Interpolation ~10x faster in Matlab for repeated calculations
  PT_dilution_curve_dt(1) = Grid_PT(Plasma_dilution_percent_dt(1)); % Gridded Interpolation ~10x faster in Matlab for repeated calculations
  % --------------------------------

  RBC_transfusion_rate(1)=0 ;
  RBC_transfusion_rate_dt(1)=0 ;
  RBC_loss_rate(1)=0 ;

  Fibrinogen_pool(1) = Initial_Blood_Volume*(1-Hct(1))*Fibrinogen_level(1) ; % R script had Hct/100 -> our Hct is a decimal not % so i deleted the 100 
  Fibrinogen_gain(1)=0 ;
  Fibrinogen_loss(1)=0 ;
  Fibrinogen_dilution_volume(1) = Initial_Blood_Volume*(1-Hct(1)) ; % R script had Hct/100 -> our Hct is a decimal not % so i deleted the 100 
  
  Plasma_transfusion_rate(1)=0 ;
  Plasma_loss_rate(1)=0 ;

  Total_CPD_loss(1)=0 ;
  CPD_rate_calculator_infused_dt(1)=0 ;
  AS_rate_calculator_infused_dt(1)=0 ;
  CPDAS_loss_rate(1)=0 ;
  Total_inert_fluid_transfused(1)=0 ;
  
  Platelet_transfusion_rate(1)=0 ;
  Platelets_pool(1) = Adjusted_platelet_count(1)*10^3*Initial_Blood_Volume ;
  Platelets_gain(1)=0 ;
  Platelets_loss(1)=0 ;
  Uncorrected_platelets_count(1) = Adjusted_platelet_count(1)/10^3 ;
  
  ICF(1) = 2/3*TBW(1) ;  
  RBCF(1) = Initial_Blood_Volume*Hct(1) ; % I removed the /100 from R script. in matlab Hct is not percentage
  NRBCF(1) = ICF(1) - RBCF(1) ; % NRBCF: non-red blood cell intracellular fluid
  ECF(1) = 1/3*TBW(1) ;
  Vpl(1) = Plasma_compartment(1) ;
  V_I(1) = ECF(1) - Vpl(1) ;
  V_ISF_initial(1) = V_I(1) ;
  
  NFR(1:N) = (1/N)*( 2.5 / sectomin ) ; % Seheult 2019, NFR(1) is 2.5 ml/min -> converted to ml/sec
  % NFR(1) = ~0.4 ml/sec 
  % !!! Also rather than add dt in all uses of NFR (to get a unit of ml) here I just multipled by dt

  Osmolarity(1)=0.30; % (mOsm/mL)
  Plasma_Osmolarity(1) = Osmolarity(1) ;
  ECF_Osmolarity(1) = Osmolarity(1) ;
  ICF_Osmolarity(1) = Osmolarity(1) ;
  ISF_Osmolarity(1) = Osmolarity(1) ;
  RBCF_Osmolarity(1) = Osmolarity(1) ;
  NRBCF_Osmolarity(1) = Osmolarity(1) ;
  TBW_Osmoles(1) = TBW(1)*Osmolarity(1) ;
  ICF_Osmoles(1) = ICF(1)*Osmolarity(1) ;
  ECF_Osmoles(1) = ECF(1)*ECF_Osmolarity(1) ;
  Plasma_Osmoles(1) = Vpl(1)*Plasma_Osmolarity(1) ; % unit is mOsm (ml * mOsms/ml)
  ISF_Osmoles(1) = ECF_Osmoles(1) - Plasma_Osmoles(1) ;
  RBCF_Osmoles(1) = RBCF(1)*RBCF_Osmolarity(1) ;
  Plasma_Dextrose_Osmoles(1) = 80*Vpl(1)/100/198 ; %80 mg/dL -> PV dextrose osmoles (mOsm) = 80 mg/dL*PV/(100*MW of dextrose)
  ISF_Dextrose_Osmoles(1) = 80*V_I(1)/100/198 ;
  CPD_Dextrose_Osmoles = 9.0/70 ;
  AS_Dextrose_Osmoles = 12.2/110  ; 
  CPD_Osmolarity = 446/1000 ;
  AS_Osmolarity = 454/1000 ;

  Crystalloid_infusion_rate_dt(1)=0 ;
  Osmoles_difference(1)=0 ;
  Osmoles_change(1)=0 ;
  Total_blood_loss(1) = J_bleed(1) ;

  Hb_pool(1) = Hct(1)/3*((RBCF(1)+Vpl(1))) ; % R script had Hct/100 -> our Hct is a decimal not % so i deleted the 100 
  Hb_gain(1)=0 ;
  Hb_loss(1)=0 ;
  Hb_level(1) = ( Hct(1)/3 ) *100 ;
  RBCF_loss(1)=0 ;
  Colloid_compartment(1) = Plasma_compartment(1) ;
  Colloid_loss_rate(1)=0 ;
  NRBCF_Osmoles(1) = ICF_Osmoles(1) - RBCF_Osmoles(1) ;
  Plasma_Dextrose_Osmoles_Metabolized(1)=0 ;
  
  Osmolarity_initial = Osmolarity(1);
  RBCF_Osmolarity_initial = RBCF_Osmolarity(1) ;

  % this might need to be changed and made stochastic? --------------
    Hct_O2=0.5;     %O2 per ml RBC
  % -------------------------------------------

  % CV: 7-8-23 -----
  MCHC(1:duration) = 0 ;
  MCHC(1) = Hb_level(1) / Hct(1) ;
  % CV: 7-8-23 -----

% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
%% ---- Define Initial Bleeding Rate (requires Calculated Blood Volume(1) ) ---------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------

% * ATLS guidelines don't have a clear "time frame" for which a patient
% loses a specific percentage of blood. 
% Ex. So when an ATLS class III loses 30% blood volume, i could not find a
% reference for how quickly that happens? Is it in 10min, 30 min, 4 hours? etc.
% * To approximate this, we decided on ~30 minutes (which i am calling "BloodlossEstimator")
BloodlossEstimator = 30; 

if ATLS_class==2
    Vol_loss_floor=15; 
    Vol_loss_ceiling=30; 
    PercentBloodVol_Lost=((Vol_loss_ceiling-Vol_loss_floor)*rand + Vol_loss_floor) ; % randomly pick an initial bleeding rate (ml/sec)
    BloodlossPerSec=(Initial_Blood_Volume*(PercentBloodVol_Lost/100)) / (BloodlossEstimator*sectomin);
elseif ATLS_class==3
    Vol_loss_floor=30; 
    Vol_loss_ceiling=40;  
    PercentBloodVol_Lost=((Vol_loss_ceiling-Vol_loss_floor)*rand + Vol_loss_floor) ; % randomly pick an initial bleeding rate (ml/sec)
    BloodlossPerSec=(Initial_Blood_Volume*(PercentBloodVol_Lost/100)) / (BloodlossEstimator*sectomin);
elseif ATLS_class==4
    Vol_loss_floor=40; 
    Vol_loss_ceiling=100;
    PercentBloodVol_Lost=((Vol_loss_ceiling-Vol_loss_floor)*rand + Vol_loss_floor) ; % randomly pick an initial bleeding rate (ml/sec)
    BloodlossPerSec=(Initial_Blood_Volume*(PercentBloodVol_Lost/100)) / (BloodlossEstimator*sectomin);
end

% ------ comment out to randomize ----------
if StochasticRun==0 && GDTmodule == 0
    BloodlossPerSec = 2.0 ; 
    
elseif StochasticRun==0 && GDTmodule == 1
    % If running GDT -> Show class 3 patient with lower bleed and "stop"
    BloodlossPerSec = 1.0 ; 
end
% ------ comment out to randomize ----------
% BloodlossPerSec =  0.0 ; % No bleeding % Comment out for no bleeding

J_bleed_initial = BloodlossPerSec;

% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% ---- Define Initial Bleeding Rate (requires Calculated Blood Volume(1) ) ---------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------


% -------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------
%% Consumption Scaling Factors ----------------------------------------------------------
% -------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------

% The following section randomizes and sets scaling for RBCF, Plasma, Colloid, Fibrinogen, and Platelet loss
% due to consumption of coagulation factors during bleeding
%
% These factors are !!!Arbitrary!!! (no reference found, but discussed in LIMITATIONS) and have been scaled by C. Vieni and J.
% Seheult.

% See Seheult 2019, appendix, hemostatic module for reference:
% i.e. the rate of consumption due to clot formation and other hemostatic
% processes which does not include losses due to bleeding, (at 1 minute) were: 15 mL/min for RBC, 45
% 8 mL/min for plasma, 60 mg/min for fibrinogen and 2.0x1010/min for PLTs
% 
% IN THIS SCRIPT -> These have been roughly scaled to account such that:
% 1. From Seheult, et. al 2019 -> initial bleeding rate defined as 135 ml/min
% 2. Each patient will have a unique J_bleed_initial
% 3. From J_bleed_initial (ml/s) -> convert to ml/min -> then scale with 135 ml/min
% So for stochastic patients -> assuming bleeding rate 135 ml/min ->
% consumption will be "1", but a less "brisk bleed" (50ml/min) loss due to consumption will be less
% 4. Then multiply scaled Bleeding rate by the bleeding rate of the current cycle

% --------------------
% ----- Step 1 -------
% --------------------
% Exponential Scale Fact Conversion:
% y = A x exp(- lambda * x) where lambda = decay rate
% exp(-0.01 *240) = exp(-lambda * duration) = exp(-lambda * 15000)
lambda = (0.01 * 240) / (duration-equilibrationC) ; % where 240 = length of script in Seheult et al 2019

% --------------------
% ----- Step 2 -------
% --------------------

% Our original goal was that ~2-5% percent change from cycle to cycle (1 sec not 1/N) for all consumption factors
% Jansen's Original values from Seheult 2019 were a bit "too high" in that too much consumption takes place
% Upon review we also felt that consumption occurs differently based on the bleeding rate 
% I.e. the thought is that during transfusion a certain "consumption value"
% is reached such that consumption of platelets would exactly equal the
% amount of platelets being infused/mobilized from the spleen. Given
% different bleeding rates, the spleen would "choose" to mobilize different amounts of
% platelets.
% !!!!! Hence a NEW MODULE was initiated in which consumption factors are
% randomized based on ATLS class.

% !!!! Additionally, in a serious bleed there is also a chance for trauma
% induced coagulopathy (TIC). In Clss3 and Cls4 we say there is a small
% chance a patient randomizes to develop TIC (comparable to a hidden bleed)
% which then increases the rate of coagulation factor/plt consumption
% (which would increase the chance of death)

% ----------------------------------
% ------ Trauma induced coagulopathy ----------
TraumaCoagulopathy_Percentile_cl2= [ repmat(0,1,99), repmat(1,1,01)];
TraumaCoagulopathy_Percentile_cl3= [ repmat(0,1,95), repmat(1,1,05)];
TraumaCoagulopathy_Percentile_cl4= [ repmat(0,1,75), repmat(1,1,25)];
% ----------------------------------
% ----------------------------------

if ATLS_class==2
    % RBCF_Consump_factor_floor=0; 
    % RBCF_Consump_factor_ceiling=2;
    RBCF_Consump_factor_floor=0; 
    RBCF_Consump_factor_ceiling=1.3;

    % Fibrino_consumption_floor=0; 
    % Fibrino_consumption_ceiling=5; 
    Fibrino_consumption_floor=0; 
    Fibrino_consumption_ceiling=3.33; 

    % Plt_consmp_flr=0;
    % Plt_consmp_ceil=2e9;
    Plt_consmp_flr=0;
    Plt_consmp_ceil=1.3e9;

    % INR_pls_consmp_flr=0;
    % INR_pls_consmp_ceil=5;
    INR_pls_consmp_flr=0;
    INR_pls_consmp_ceil=1.66;
    % INR_pls_consmp_flr=0;
    % INR_pls_consmp_ceil=1.0;

    TIC_Index=randi([1,length(TraumaCoagulopathy_Percentile_cl2)],1);
    TIC_onoff = TraumaCoagulopathy_Percentile_cl2(TIC_Index);
elseif ATLS_class==3
    % RBCF_Consump_factor_floor=2; 
    % RBCF_Consump_factor_ceiling=5;
    RBCF_Consump_factor_floor=1.3; 
    RBCF_Consump_factor_ceiling=3.3;

    % Fibrino_consumption_floor=5; 
    % Fibrino_consumption_ceiling=10;
    Fibrino_consumption_floor=3.3; 
    Fibrino_consumption_ceiling=6.6;

    % Plt_consmp_flr=2e9;
    % Plt_consmp_ceil=5e9;
    Plt_consmp_flr=1.3e9;
    Plt_consmp_ceil=3.3e9;

    % INR_pls_consmp_flr=5;
    INR_pls_consmp_flr=1.66;
    % INR_pls_consmp_flr=1.0;
    INR_pls_consmp_ceil=2.5;

    TIC_Index=randi([1,length(TraumaCoagulopathy_Percentile_cl3)],1);
    TIC_onoff = TraumaCoagulopathy_Percentile_cl3(TIC_Index);
elseif ATLS_class==4 
    % RBCF_Consump_factor_floor=5; 
    % RBCF_Consump_factor_ceiling=10;
    RBCF_Consump_factor_floor=3.3; 
    RBCF_Consump_factor_ceiling=6.6;

    % Fibrino_consumption_floor=10; 
    % Fibrino_consumption_ceiling=20;   
    Fibrino_consumption_floor=6.6; 
    Fibrino_consumption_ceiling=13.3;   

    % Plt_consmp_flr=5e9;
    % Plt_consmp_ceil=8e9;
    Plt_consmp_flr=3.3e9;
    Plt_consmp_ceil=5.3e9;

    % INR_pls_consmp_flr=5;
    % INR_pls_consmp_flr=10;
    INR_pls_consmp_flr=4;
    INR_pls_consmp_ceil=6.66;
    % INR_pls_consmp_flr=2.5;
    % INR_pls_consmp_ceil=4.5;

    TIC_Index=randi([1,length(TraumaCoagulopathy_Percentile_cl4)],1);
    TIC_onoff = TraumaCoagulopathy_Percentile_cl4(TIC_Index);
end

% ------ comment out to randomize ----------
if StochasticRun==0
    TIC_onoff = 0 ;
    % TIC_onoff = 1 ;
    % TIC_onoff = MultiVariable;
end
% ------ comment out to randomize ----------


% If patient has Trauam induced coagulopathy then increase consumption rates
if TIC_onoff == 1
    % RBCF_Consump_factor_floor=10; 
    % RBCF_Consump_factor_ceiling=15; 
    RBCF_Consump_factor_floor=6.66; 
    RBCF_Consump_factor_ceiling=10; 

    % % Fibrino_consumption_floor=20; 
    % Fibrino_consumption_ceiling=60;   
    Fibrino_consumption_floor=13.3; 
    Fibrino_consumption_ceiling=40;   

    % Plt_consmp_flr=8e9;
    % Plt_consmp_ceil=10e9;
    Plt_consmp_flr=5.3e9;
    Plt_consmp_ceil=6.6e9;

    % INR_pls_consmp_flr=10;
    % INR_pls_consmp_ceil=15;
    INR_pls_consmp_flr=6.66;
    INR_pls_consmp_ceil=10;
    % INR_pls_consmp_flr=4.5;
    % INR_pls_consmp_ceil=6.66;
end


RBCF_Consump_factor =  (RBCF_Consump_factor_ceiling-RBCF_Consump_factor_floor)*rand + RBCF_Consump_factor_floor ;
FibrinoConsump_factor =  (Fibrino_consumption_ceiling-Fibrino_consumption_floor)*rand + Fibrino_consumption_floor ;
PlasConsump_factor =  (INR_pls_consmp_ceil-INR_pls_consmp_flr)*rand + INR_pls_consmp_flr ;
PltConsump_factor =  (Plt_consmp_ceil-Plt_consmp_flr)*rand + Plt_consmp_flr ;

% ------ comment out to randomize ----------
if StochasticRun==0 && TIC_onoff == 0
    % RBCF_Consump_factor = 10;
    RBCF_Consump_factor = 6.66;
    % FibrinoConsump_factor =  20;
    FibrinoConsump_factor =  13.3;
    % PltConsump_factor =  5e9;
    PltConsump_factor =  3.3e9;
    PlasConsump_factor =  6.66;
    % PlasConsump_factor =  4.5;

elseif StochasticRun==0 && TIC_onoff == 1
    % RBCF_Consump_factor = 15;
    RBCF_Consump_factor = 10;
    % FibrinoConsump_factor = 60;
    FibrinoConsump_factor = 40;
    % PltConsump_factor =  8e9;
    PltConsump_factor =  5.3e9;
    PlasConsump_factor =  10;
    % PlasConsump_factor =  6.66;

end
% ------ comment out to randomize ----------



% -------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------
% End of scaling Factors for RBCF, Plasma, Colloid, Fibrinogen, and Platelet loss
% due to consumption of coagulation factors during bleeding
% -------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------

% --------------------------------------------------------------------------------------------
% --------------------------------------------------------------------------------------------
% ---- Calculate tmax, delay between atrial contraction and ventricle filling -------
% --------------------------------------------------------------------------------------------
% --------------------------------------------------------------------------------------------

% ---- original ------
% tmax=round((400-1.8*c.HR*p.HR)/(1000*dt));
% ---- original ------
% Jamals thesis pg, 34:  The time variable 𝑡𝑛 = t / tmax, in Eq.2.4, is the time relative to the heart cycle period (𝑡𝑚𝑎𝑥).
tmax(1:duration+1)=0;
tmax(1:equilibrationA)=round(secperbeat*N,0);
% For Reference: secperbeat = sectomin/HR(1)

% https://cvphysiology.com/arrhythmias/a003#:~:text=Sequence%20of%20Cardiac%20Electrical%20Activation,(red%20number%20in%20figure).
% Atrial activation is complete within about 0.09 sec (90 msec) 
% following SA nodal firing. After a delay at the AV node, the septum 
% becomes activated (0.16 sec). All the ventricular mass is activated
% by about 0.23 sec.

% ---- original ------
% delay(1)=round(0.160/(SecPerBeatPerCycle(1))); % idk where .160 comes from -> I think its Atrial systole which googling around I found lasts ~100 ms 
% delay(2)=round(0.160/(SecPerBeatPerCycle(1)));
% delay(3)=0;
% delay(4)=0;
% ---- original ------

delay(1:4)=0;
% CV (6/3/25): Cannot find the reference for where I got this equation from....
% delay(1:2)=round(-0.351*HR(1) + 176.7) ; --> delay range from HR50-120 == 159 - 134

% CV (6/3/25): Instead found this equation/reference
% --- Reference 1 ----
% https://www.sciencedirect.com/science/article/abs/pii/S0022073677800058
% P-R interval in relation to heart rate during exercise and the influence
% of posture and autonomic tone -> Jan-Henrik Atterhög & M.D. Enno Loogna 
% PR=0.287 * HR(1) + 182.9 ;
% delay(1:2)=round(0.287 * HR(1) + 182.9) ; % For HR60-100 -> PR=200 - 212
% Fig 2. -> Graph of HR vs. PR (can be used for interpolation, but will slow down code) 

% --- Reference 2 ----
% https://pmc.ncbi.nlm.nih.gov/articles/PMC6500573/
% Heart rate-adjusted PR as a prognostic marker of long-term ventricular arrhythmias and cardiac death in ICD/CRT-D recipients
% Yu-Qiu Li et al, 2019
% Not chosen as I could not access the paper.
% PR interval = 160 ± 40 ms
% PR_mean = 160.0 ;
% PR_std = 40;

% --- Reference 3 ----
% https://pubmed.ncbi.nlm.nih.gov/21784432/
% Heart rate adjustment of PR interval in middle-aged and older adults
% Elsayed Z Soliman, Pentti M Rautaharju, 2012
% Not chosen as PR increases with HR!
% A subsequent search for optimal rate-adjusted PR (PRa) formula that eliminates PR dependence on HR within each age group produced the formula:
% PRa = PR + 0.26 (HR - 70) for age group younger than 60 years and PRa = PR + 0.42 (HR - 70) for age group 60 years or older.
% PR_mean = 163.0 ;
% PR_std = 26;
% 
% PR_init = ( ((PR_mean+PR_std)-(PR_mean-PR_std))*rand + (PR_mean-PR_std) ) ;
% % ------- comment out to randomize -----------
% if StochasticRun==0
%     PR_init = 160 ;
% end
% % ------- comment out to randomize -----------
% 
% if PtAge < 60
%     delay(1:2) = round(PR_init + 0.26 * (HR(1) - 70)) ; % --> delay range from HR50-120 == 154 - 173
% else 
%     delay(1:2) = round(PR_init + 0.42 * (HR(1) - 70)) ; % --> delay range from HR50-120 == 151 - 181
% end

% --- Reference 4 ----
% https://pmc.ncbi.nlm.nih.gov/articles/PMC4532042/
% PR Interval Behavior During Exercise Stress Test
% Jae Ung Lee  et al., 1995
% ~134 "normal" pts who first presented w/ chest pain & 148 civilian pilots
% All Control: 0.69 *HR + 213
% All Patient group: -0.5 *HR + 208
% Male: -0.52 * HR + 209 --> HR50 - 120 = PR 183 to 146
% Female: -0.43 * HR +207 --> HR50 - 120 = PR 185 to 155

if ptsex == 0
    delay(1:2) = round(-0.52 * HR(1) + 209) ; % --> delay range from HR50-120 == 154 - 173
else 
    delay(1:2) = round(-0.43 * HR(1) + 207) ; % --> delay range from HR50-120 == 151 - 181
end

% -----------------------------------------------------------------------------
% -----------------------------------------------------------------------------
% ---------- Initialize Vol. (V), Pres. (P), Flow (Q) for aortic --------------
% ---------- Segments, branches, vein, pulmonary segments ---------------------
% -----------------------------------------------------------------------------
% -----------------------------------------------------------------------------

% Symbols
% Seg = Aorta segment , bnch = Aortic branch Pulm = Pulmunary segment 
% Vein = systemic vein , P: pressure V: volume Q: Flow
% Auxiliary vectors :: 
% Qseg_bnch: segments branches, 
% Pbnch_inp: branches input pressures
% Ppulm_out: pulmunary output load pressures
% Qpulm_inp: pulmunary input flow

% Volume scaling factor: Scaling factor used to randomize segment volumes
% based off calc. blood volume / 5600 w/ 5600 the "ideal" blood volume
% Calc_BloodVol_Correction = 1.0 ; 
% Calc_BloodVol_Correction = Calculated_blood_volume(1) / 5600;

if ptsex==0
    Calc_BloodVol_Correction = Initial_Blood_Volume / 5600;
else
    Calc_BloodVol_Correction = Initial_Blood_Volume / 4500;
end

%  ---------------------------------------
%  ---- Correction to for -------------
%  ---- pts with same height, weight -------
%  -------  --------------------------------

% ---------------------
% Casey ADDED -> Randomize Heart Chamber Volumes
% ---------------------

% https://www.ahajournals.org/doi/10.1161/CIRCIMAGING.113.000690?url_ver=Z39.88-2003&rfr_id=ori:rid:crossref.org&rfr_dat=cr_pub%20%200pubmed
% Stefan Pfaffenberger 2013, in appendix - cardiac chamber calculator
    
% Ptsex -> male=0; female = 1
% Height = cm; Weight = kg; Age = years
% first number is "intercept"

% In above paper, RV volume not given
% In this paper: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4676454/
% Review of how to calculate RV volume from 2D RV views -> seems like its
% difficult and not routinely done. For simplicity maybe use Area-length method
% which underestimates slightly?
% RV_vol=0.85*(RVEDD/cmtomm)*RVE_Area ; 
% RV_vol=0.85*(RVE_Area^2)/(RVEDD/cmtomm) ;  % uncomment
% RV_vol = 2/3*(RVE_Area^2)/(RVEDD/cmtomm) ; 

LVEDVol = -39.37731 + (height*0.73703) + (ptsex*(-9.47838)) + (PtAge* (-0.33895)) + (weight*0.42808) ;
LAVol = -34.73810 + (height*0.31554) + (ptsex*(0)) + (PtAge* (0.10538)) + (weight*0.21533) ;
RAVol = 18.97912 + (height*0) + (ptsex*(-8.55635)) + (PtAge* (0)) + (weight*0.27999) ;
RVEDD = 15.94580 + (height*0.07014) + (ptsex*(-2.35620)) + (PtAge* (0)) + (weight*0.04375) ;
RVE_Area = -0.97314 + (height*0.1004) + (ptsex*(-2.62433)) + (PtAge* (-0.03906)) + (weight*0.09270) ;
RV_vol=  0.85*(RVE_Area^2)/(RVEDD/cmtomm) ; 

% ---------------------------------------------
% ------------ Heart Chambers -----------------
% ---------------------------------------------

Left_Ventricle(1:3,1:N)=0 ; % index 1
Left_Ventricle(1,1)=LVEDVol ; % Volume
Left_Ventricle(2,1)=10 ; % Pressure
Left_Ventricle(2,1)=100 ; % Pressure
Left_Ventricle(3,1)=0 ; % Flow

Right_Ventricle(1:3,1:N)=0 ; % index 2
Right_Ventricle(1,1)=RV_vol ; % Volume
Right_Ventricle(2,1)=8 ; % Pressure
Right_Ventricle(3,1)=0 ; % Flow

Left_Atrium(1:3,1:N)=0 ; % index 3
Left_Atrium(1,1)=LAVol ; % Volume
Left_Atrium(2,1)=10 ; % Pressure
Left_Atrium(3,1)=0 ; % Flow

Right_Atrium(1:3,1:N)=0 ; % index 4
Right_Atrium(1,1)=RAVol ; % Volume
Right_Atrium(2,1)=8 ; % Pressure
Right_Atrium(3,1)=0 ; % Flow

% ------ comment out to randomize ----------
if StochasticRun==0
    Left_Ventricle(1,1) = 120 ; % Volume
    Right_Ventricle(1,1) = 120 ; % Volume
    Left_Atrium(1,1) = 20 ; % Volume
    Right_Atrium(1,1) = 20 ; % Volume
end
% ------ comment out to randomize ----------


% Jamal's initial volume for: LVEDV = 120 ; RV=120; LA=20; RA=20
LV_Correction = 120 / Left_Ventricle(1,1) ;
RV_Correction = 120 / Right_Ventricle(1,1) ;
LA_Correction = 20 / Left_Atrium(1,1) ;
RA_Correction = 20 / Right_Atrium(1,1) ;


% ---------------------
% Unfilled Heart Chamber Volumes
% ---------------------
% CV: I think V0 = the zero volume intercept of the end systolic pressure/volume relationship
% Barnea/Sheffer 1992 -> "Volume axis intercept" in appendix (15 for LV, 50 for RV
% In text described as: "V0 is a constant equal to the volume axis
% intercept of the Emax line in the P-V plane and Eln(t) and Ern(t) are
% normalized Ventricular pressure-volume relations"
 
% % normalized Elastance -> From Barnea And Sheffer 1992 -> Appendix
% En_LeftVentricle = [0.158, 2.685, -1.841] * LV_Correction;
% En_Atrium = [0.05, 0.85, -0.65] * LA_Correction;
% En_rightvent = [-1.934, 6.568, -3.374] * RV_Correction;


% ------ Jamal Original --------
% V0=[15.0, 25.0, 5.0, 5.0];.
% ------ Jamal Original --------

% "Unfilled" volume of each heart chamber corrected for total volume
V0_HeartChamber=[15.0/LV_Correction, 50.0/RV_Correction, 5.0, 5.0] ; % should be divided = if LV = 91mls, LV0 should be smaller
% V0_HeartChamber=[15.0*LV_Correction, 50.0*RV_Correction, 5.0, 5.0] ;
% V0=[15.0*LV_Correction, 25.0*RV_Correction, 5.0, 5.0] ;
% V0=[15.0*LV_Correction, 25.0*RV_Correction, 5.0*LA_Correction, 5.0*RA_Correction] ;
% V0=[40.0*LV_Correction, 50.0*RV_Correction, 5.0, 5.0] ;



% "Unfilled" volume of venous system corrected for total volume
% Jamals' code had 1750 as the "unfilled volume" without any reference
% ---- original ------
% V0sv(1:duration)=1750 * (Calc_BloodVol_Correction) ;
% ---- original ------

% Per Rother 1983
% https://journals.physiology.org/doi/epdf/10.1152/physrev.1983.63.4.1281 

% pg 1295 -> "Stressed blood volume is --25 ml/kg under normal conditions
% (93, 143,279, 328, 350)" --> 25ml/kg * 70kg (average male) = 1750
% Going to their references I see:
% 279: Pressure Volume curves in live intact dogs
% 328: Shoukas and Sagawa Total systemic vascular compliance -> in dogs
% 350: Total circulatory capacity in the rat
% Clinical death and the measurement of stressed vascular volume, Magder, 1998
% https://journals.lww.com/ccmjournal/fulltext/1998/06000/Clinical_death_and_the_measurement_of_stressed.28.aspx?casa_token=7QOiFEtLG4UAAAAA:AY3UFhGtm4mQjZukBSTu9md1Hz2AaJB9NZdDdbBCOA6s4mH6aH-4h0RbUR2DrK0cqrWR8C7UfIkmzrBiZAke3rc
% Stressed volume was 20.2 +/- 1.0 mL/kg, which is 30% of the predicted blood volume of these patients.

% CV note: this seems like "best guess" from the literature...
% V0_systemic_vasculture(1:duration)= 25 * weight ; % 25 ml/kg * weight
% CV note 3-29-25 -> I think the equation ^^^^ above overestimates w/ 25
% (since all our patients are > 70kg) in pt5 "unstressed" volume of 1907ml
% = 46% of calc blood vol -> 1907/4106
% V0_systemic_vasculture(1:duration)= 0.35*Calculated_blood_volume(1) ; % 1750/5000 = 35%

V0_vein(1:duration)= (1.0*randn(1,1) + 20.2) * weight ; % 20.2 ml/kg * weight
if V0_vein(1) > 0.30*Initial_Blood_Volume
    V0_vein(1:duration)= 0.30*Initial_Blood_Volume ;
end

%  ---------------------------------------
%  ---- Correction to randomize SBP for ----
%  ---- pts with same height, weight -------
%  ---------------------------------------


% --------------------------------------------------
% --------------- Aortic Segments --------------
% --------------------------------------------------

% # of aortic segments (9 total segments)
    N_seg = 9 ;
    Qseg(1:N_seg,1:N)=0;
    % PROBABLY WANT TO CHANGE RANDOMIZE this INITIALIZATION w/ weight / 70kg normalized weight;
% original --------------------
%     Vseg(1,1:N)= 11.910 ; 
%     Vseg(2,1:N)= 20.379;
%     Vseg(3,1:N)= 23.571;   
%     Vseg(4,1:N)= 17.254;        
%     Vseg(5,1:N)= 12.629;
%     Vseg(6,1:N)= 9.243;
%     Vseg(7,1:N)= 3.653;
%     Vseg(8,1:N)= 5.789;
%     Vseg(9,1:N)= 4.237;
% --------------------------------
   
% Casey modified ------------------------
    Vseg(1,1:N)=11.910 * Calc_BloodVol_Correction ; 
    Vseg(2,1:N)=20.379 * Calc_BloodVol_Correction ;
    Vseg(3,1:N)=23.571 * Calc_BloodVol_Correction ;   
    Vseg(4,1:N)=17.254 * Calc_BloodVol_Correction ;     
    Vseg(5,1:N)=12.629 * Calc_BloodVol_Correction ;
    Vseg(6,1:N)=9.243 * Calc_BloodVol_Correction ;
    Vseg(7,1:N)=3.653 * Calc_BloodVol_Correction ;
    Vseg(8,1:N)=5.789 * Calc_BloodVol_Correction ;
    Vseg(9,1:N)=4.237 * Calc_BloodVol_Correction ;
% Casey modified ------------------------

    Qseg_bnch(1:N_seg,1:N)=0;

% --------------------------------------------------
% ----- End of Aortic segment ---------------------
% --------------------------------------------------

% ---------------------------------------------------------
% -------------------- Aortic Branches --------------------
% ---------------------------------------------------------

    % # of branches off of the aorta (7 total branches)
    N_branch=7;
    Qbnch_inp(1:N_branch,1:N)=0;
    Qbnch_out(1:N_branch,1:N)=0; 
    % Volumes
%     Vbnch(1,1:N)=40 ;
%     Vbnch(2,1:N)=100 ;
%     Vbnch(3,1:N)=150 ;
%     Vbnch(4,1:N)=260 ;
%     Vbnch(5,1:N)=200 ;
%     Vbnch(6,1:N)=50 ;
%     Vbnch(7,1:N)=200 ;

% Casey modified -------
    Vbnch(1,1:N)=40 * Calc_BloodVol_Correction ;
    Vbnch(2,1:N)=100 * Calc_BloodVol_Correction ;
    Vbnch(3,1:N)=150 * Calc_BloodVol_Correction ;
    Vbnch(4,1:N)=260 * Calc_BloodVol_Correction ;
    Vbnch(5,1:N)=200 * Calc_BloodVol_Correction ;
    Vbnch(6,1:N)=50 * Calc_BloodVol_Correction ;
    Vbnch(7,1:N)=200 * Calc_BloodVol_Correction ;
% ------------------------

    % Pressure
    Pbnch_inp(1:N_branch,1:N)=0; 

% Elastance & intial volume w/ 0 pressure (V0b):
% Elastance, the reciprocal of compliance
% https://link.springer.com/content/pdf/10.1007/0-387-22706-7_15.pdf
% Some rough approximations of resistance and compliance for circulatory system

% original:  ----------
    Eb=[1.75,0.7,0.467,0.27,0.35,1.4,0.35];
    V0b=[20,50,75,130,100,25,100];
% ---------------------

    V0b=Calc_BloodVol_Correction * [20,50,75,130,100,25,100];


% Resistance in the Arterial Branchs (unit: mmHg * sec/ml )
    R_brnch_art(1:N,1:N_branch)=0 ;
    R_brnch_art(1,1:N_branch) = [15.57, 6.2, 4.14, 2.32, 3.00, 11.85, 2.91 ];
    R_brnch_vein(1:N,1:N_branch)=0 ;
    R_brnch_vein(1,1:N_branch) = [7.27, 2.91, 1.94,  1.12, 1.45, 5.82, 1.45 ];
    
    R_brnch_art_avg(1:duration,1:N_branch)=0 ;
    R_brnch_vein_avg(1:duration,1:N_branch)=0 ;

% --------------------------------------------------
% -------- End of Aortic Branches ------------------
% --------------------------------------------------

% ---------------------------------------------------------
% ------------Pulmonary circulation  --------------------
% ----------------------------------------------------------
    N_pulm = 3;
    % 3 total segments
 
% original ----
% Rp=[0.267 0.11 0.004];%[0.267, 0.11, 0.004];%original)0.267
% Ep= [0.2 0.18 0.08]; %[0.2,0.18,0.08];
% EV0p=[40,70,122]; -> CV 3-28-25 -> CHANGED VARIABLE NAME TO V0_pulm ->
% unsure why there is "E"
% original ----

    % CV modified: ---------
    % Resistance:
    R_pulm(1:N,1:N_pulm)=0 ;
    % R_pulm(1,1:N_pulm)=[0.267 0.11 0.004];%[0.267, 0.11, 0.004];%original)0.2673
% From what I can tell in Barnea and Sheffer paper:
% R_AP = 'Pulmonary arterial characteristic resistance" = 0.01
% R_CP = 'Pulmonary capillary resistance" = 0.055
% R_VP = "Pulmonary venous resistance" = 0.025
    R_pulm(1,1:N_pulm)=[0.01 0.055 0.025]; % Barnea and Sheffer version
    % R_pulm(1,1:N_pulm)=[0.267 0.11 0.004]; % Jamal 2014 Version

    R_pulm_avg(1:duration, 1:N_pulm)=0 ;
    % Elastance
    E_pulm=[0.2 0.18 0.08]; %[0.2,0.18,0.08];

% CV - 4/5/25 -> Found one reference for compliance estimation in the lung
% Mathematical model to study fluid and protein transfer in pulmonary edema
% in man - Fred Wiener, et al. 1983
% -> "Assuming that edema lung volume is increased about 1000ml above the
% normal, while interstitial pressure rises by 5 mmHg, the compliance G is
% 200ml/mmHg."
% Compliance = 1/elastance = 1/200 = 0.005

    
    % ---- original ----
    % V0_pulm=[40,70,122];
    % ---- original ------

    % Unstressed pulmonary volume
    V0_pulm=Calc_BloodVol_Correction * [40,70,122];

    % CV modified: ---------

% Original -------
%     Vpulm(1,1:N)= 120;
%     Vpulm(2,1:N)= 142;
%     Vpulm(3,1:N)= 200;
% ---------------------

% Casey modified -------
    Vpulm(1,1:N)= 120 * Calc_BloodVol_Correction;
   	Vpulm(2,1:N)= 142 * Calc_BloodVol_Correction;
    Vpulm(3,1:N)= 200 * Calc_BloodVol_Correction;
% Casey modified -------

% Original -------
    % Ppulm(1,1:N)= 32;
	% Ppulm(2,1:N)= 12;     	
   	% Ppulm(3,1:N)= 8; 
% Original -------

% Casey modified -------
    Ppulm(1,1:N)= 32 * Calc_BloodVol_Correction;
	Ppulm(2,1:N)= 12 * Calc_BloodVol_Correction;     	
   	Ppulm(3,1:N)= 8 * Calc_BloodVol_Correction; 
% Casey modified -------

    % Qpulm initial values computed for the first cycle from flow equations
    % original ----
    % Qpulm(1,1:N)= max((Ppulm(1,1:N)-Ppulm(2,1:N))/Rp(1),0);
    % Qpulm(2,1:N)= max((Ppulm(2,1:N)-Ppulm(3,1:N))/Rp(2),0);
    % original ----
    Qpulm(1,1:N)= max((Ppulm(1,1:N)-Ppulm(2,1:N))/R_pulm(1,1),0);
    Qpulm(2,1:N)= max((Ppulm(2,1:N)-Ppulm(3,1:N))/R_pulm(1,2),0);
    % Qpulm(3,1:N)= defined after for loop below;
    Ppulm_out(1:N_pulm,1:N)=0;
    Qpulm_inp(1:N_pulm,1:N)=0;

% --------------------------------------------------
% ------- End of Pulmonary Circulation -------------
% --------------------------------------------------

    % ----------------------------------------------------------
    % ----------------------------------------------------------
    % pre-allocate variables to save at end of script
    % ----------------------------------------------------------
    % ----------------------------------------------------------

    Pseg(1:N_seg,1:N)= 0;
    Pbnch(1:N_branch,1:N)=0;

    % Pre-allocate matrix to save the "average" value of VPQ at each second
    Vbnch_avg(1:N_branch,1:duration)=0 ;
    Pbnch_avg(1:N_branch,1:duration)=0 ;
    Qbnch_inp_avg(1:N_branch,1:duration)=0 ;
    Qbnch_out_avg(1:N_branch,1:duration)=0 ;

    Vseg_avg(1:N_seg,1:duration)=0 ;
    Pseg_avg(1:N_seg,1:duration)=0 ;
    Qseg_avg(1:N_seg,1:duration)=0 ;

    Vvein_avg(1:duration)=0 ;
    Pvein_avg(1:duration)=0 ;
    Qvein_avg(1:duration)=0 ;

    Vpulm_avg(1:N_pulm,1:duration)=0 ;
    Ppulm_avg(1:N_pulm,1:duration)=0 ;
    Qpulm_avg(1:N_pulm,1:duration)=0 ;

%roots- chamber1(LV) changed to dynamic calcution
Rr=[0.0022,0.044, 0, 0];
Lr=[0.0004,0,0,0];
% Rr: position 1 = Aortic root resistance, pos. 2 = Pulm artery root resistance?


Qpulm(3,1:N)= max((Ppulm(3,1)-Left_Atrium(2,1))/R_pulm(1,3),0);


for j=1:N_seg
    Pseg(j,1) =  ((a3(j)* Vseg(j,1)+a2(j))*Vseg(j,1)+a1(j))*Vseg(j,1)+a0(j);
end    
for j=1:N_branch
    % Eb is constant value for the elastance of a branch
    % V0b is initial constant volume of branches
    Pbnch(j,1)=Eb(j)*(Vbnch(j,1)-V0b(j));
        % Pbnch(j,i)=Eb(cycle,j)*(Vbnch(j,i)-V0b(j));
end 

% ---------------------
% -- Systemic Vein ----
% ---------------------

% Original --------
% Rsv=0.004;%orig 0.004;
% Esv=0.0057;%orig 0.00457
% V0sv=1750;%1750;
% ----------------

%CV modified 5-9-23 -----
R_systemic_vein(1:duration)=0.004;
Esv=0.0057 ; % Elastance of Systemic Veins
%CV modified 5-9-23 ----

% Esv=0.0057 / Vol_Scale_Factor; % Elastance of Systemic Veins



%CV 7-4-23:
% SBVpre (ml/kg)=(CO + 19.61*CVP +3.49*PCWP)*0.129
% "stressed blood volume" calculation based on the equation from: 
% https://onlinelibrary.wiley.com/doi/full/10.1002/ejhf.2254#support-information-section
% Sorimachi 2021
%CV 7-4-23:

Qvein(1:N)=0;
Vvein(1:N)= 0 ;
Vvein(1)=Initial_Blood_Volume-(Left_Ventricle(1,1)+Right_Ventricle(1,1)+Left_Atrium(1,1)+Right_Atrium(1,1)+sum(Vseg(:,1))+sum(Vpulm(:,1))+sum(Vbnch(:,1)));   

% Per Coleman 1973: Pressure in compartment = stressed volume / compliance
% if compliance = 1/elastance ->
% P = (1/compliance) * (stressed volume) = Esv * (Total Compartment volume - Unstressed volume V0)
% Gives Compliance value of 130 for Viscera and 40 for periphery 
% 1/Esv = 1/0.0057 = 175.4

% -------------------------------------------
% original:
%     Pvein(1:N)=Esv*(Vvein(1:N)-V0sv); % Esv = Elastance of Vein
Pvein(1:N)=Esv*(Vvein(1:N)-V0_vein(1)); % Esv = Elastance of Vein
% Pvein(1:N)=Esv(1)*(Vvein(1:N)-V0sv(1)); % Esv = Elastance of Vein

% ---------------------
% -- End of Systemic Vein ----
% ---------------------

Pbnch_tot(1)= ((ones(1,N_branch)*Pbnch(:,1))/N_branch);

% Aortic segment length
seg_Len = [2, 4, 6, 6, 6, 6, 3, 6, 6];
% https://www.cdc.gov/nchs/data/nhsr/nhsr122-508.pdf
% average male height: 175.3 cm (SD 6.5); woman: 161.5
% if ptsex == 0 % male
%     seg_Len = [2, 4, 6, 6, 6, 6, 3, 6, 6] * (height/161.5);
% else % female
%     seg_Len = [2, 4, 6, 6, 6, 6, 3, 6, 6] * (height/175.3);
% end
% Aortic segment initial resistance
seg_R0 =[0.0240, 0.0120, 0.0060, 0.0024, 0.0024, 0.0024, 0.0024, 0.0024, 0.0024];

% CV 6-29-23 -> Based on table 2.2 in thesis:
% seg_R0 units: mmHg * sec/ml
% seg_R0 =[0.0152, 0.0172, 0.0201, 0.0174, 0.0333, 0.0647, 0.0523, 0.1708, 0.3211];


% Aortic Segment resistance from: Westerhof "Analog Studies of the human
% systemic arterial tree" 
% "https://pdf.sciencedirectassets.com/271132/1-s2.0-S0021929000X02734/1-s2.0-0021929069900244/main.pdf?X-Amz-Security-Token=IQoJb3JpZ2luX2VjEC0aCXVzLWVhc3QtMSJIMEYCIQDerRMqf0aECjD%2F2M6X930FNTjANiXp5uNaypAX6js3QwIhAKAoSwdjanYL7m3YH9%2BgTMsnUKJ2CJJrx%2FqayC1R%2B738KrsFCJb%2F%2F%2F%2F%2F%2F%2F%2F%2F%2FwEQBRoMMDU5MDAzNTQ2ODY1Igxb0ijVopkr5uADRX8qjwV%2BJ1HURG%2FWVGIacJwY46%2FQBgmUZKqNZtTpvw%2Bst%2FqqrUUPfBs3W54WSsDqQBFGrNdC4UGiTytK6fjbEdx1u%2F6mLwh2OTQKgsVPjBRB1ZIQf8nOlKSkcCoh0QGC8vGHpcC707Y3MDsTE0L%2BeEecRqXr2WhVWERp0S%2FuJSMxFwLLEKlfDfW6UKRVdiB17UZhYQyhEZmKbVGRM%2B4qGCEzVDfG2qjfKt9cMgjl5cekqgZ1Qj1OonAq7tApD575116Jwut6aJVVOlNya4YqVg3OpsbttVqej4tXEXfd1DU1qR0SM8aoxVUzAZ9y9%2Fz%2BEgCnKNjFoNOGu%2F7DcgugXeGNYfNwjOVlXh865nc1ZVMQUS2JdDVmiNwNW8sYnQqbj%2BYNxpbx%2BhsyYwo7o8%2FkbgK1Hti5u0ecry29Z6LktPSL%2FUYOC8z1Iems2MEcrCaKddNBZFaZ5K%2BorEv0VLS7EkXwMnKN6Fk2YsuLL%2FyQJwpBJ628Q%2BIu%2BinGRSwCO2GDgTQgIJNK9AFuzKsRX2P5COHzHUEx7LkWkpT4qhskjsFK9JrQGkSsCk9QQkKu70xv8UEaC6LMlEAc8KsjXqJU0RolTD0eRYOG9w46fDpOp83IX8GZ1EyW5Ez4S8IgQ9jnqTvNHOLrOVdvZqbbreCtIDANAwD0tpTufzd07ZiZrmP%2Ba%2FLh%2Be7wK6DPjDU8PquuHoKyMRisrAuHijESL0JNKOBDqauSRPF%2F4zeiatgx5lrWlMRVP1h5s0ApdzGwcRZ934fxYuxzBSEvdI1%2FqmuPUcVpi%2FUYqFlOUnWoVXoBw2Ws2qT4aNUPj8bpWUitMRSjNcwJ45BojrLG3k1Ax35c08L3kNyxLNYLa4pDP0kB%2F5SDZYthMIPQ96QGOrAB82XhvDfR96SkkdJhdZMno836QbAVDPy0L2Gix%2Fj%2FUHKcM23pOli06vOGTBWd%2FRkznXCjr%2F6CGlPJtDw5rmuDQzYx96ab4tV3brhkNZsblDnhfWI%2BpCL4QFHZ0%2B6U9PznaW3PMvS8mD0kq2JCEnXtyBZe5eyl8YnqmLNq%2BkapcNPZeywIrYa4npmPwrUPYkPWvXBoMcdsoTTkwnl%2B6J5ooyrLK3fytIGMHc4mPZJ55Gg%3D&X-Amz-Algorithm=AWS4-HMAC-SHA256&X-Amz-Date=20230629T215806Z&X-Amz-SignedHeaders=host&X-Amz-Expires=300&X-Amz-Credential=ASIAQ3PHCVTYTEGXNGOC%2F20230629%2Fus-east-1%2Fs3%2Faws4_request&X-Amz-Signature=7826a60c939bd2b09583aaf1011d4dcb482dcbe35ae94f4ebd751ade9bc29a5c&hash=a49a975c0cebb6f349fbe068536bbb029dcd04ee81692c4e4968610c7ff90d35&host=68042c943591013ac2b2430a89b270f6af2c76d8dfd086a07176afe7c76c2c61&pii=0021929069900244&tid=spdf-8ace794e-dc22-46e3-8a2c-bbd2f3341a14&sid=e55284cb79a1564b7c0840c432a33435d3b1gxrqa&type=client&tsoh=d3d3LnNjaWVuY2VkaXJlY3QuY29t&ua=161657030254510a07&rr=7df16dd16a5626c3&cc=us"
% units of (g cm^-4 sec^-1)
% 9 aortic segments:
% 1. Ascending aorta
% 2. Arch of the aorta
% 3-6 thoracic aorta
% 7-9 abdominal aorta

% from paper:
% 1. Ascending aorta --> 0.0327 & 0.0358
% 2. Arch of the aorta -> 0.0971 & 0.227
% 3-6 thoracic aorta -> 0.397 , 1.62, 2.31
% 7-9 abdominal aorta -> 2.31, 2.88, 3.58

% seg_R0 =[0.0327, 0.227, 0.397, 1.62, 2.31, 2.31, 2.88, 3.58, 3.58];
% According to google: 1 (g * (cm^(-4))) / second=0.000750061683 (mmHg
% second) / ml ?????

% Aortic segment initial inductance
% ---- Jamal's original -----
% seg_L0 =0.8*[ 0.00008  0.00008  0.00008  0.00016 0.00016  0.00016 0.00016 0.00016 0.00016];
% ---- Jamal's original -----
seg_L0 =8e-5*[ 0.8,  0.8,  0.8, 1.6, 1.6, 1.6, 1.6, 1.6, 1.6];

% From Jamal thesis: Ra == resistance (𝑅𝑠𝑒𝑔,𝑘(𝑡)) & La == inductance (𝐿𝑠𝑒𝑔,𝑘(𝑡))
% of each aortic segment (k)


% viscos_fac * exp(2.6*0.44) / aka gamma in Jamal thesis 
% is modififed version of equation 8 in Barnea and
% Sheffer 1992 (A computer model for analysis of fluid resuscitation).
% In eq 8. Rn = R_On * u_r
% u_r=0.32 * e^(2.6*Hct)
% in our equation visc_fac=0.3185
% According to table A1 -> R_on (mmHg sec/ml) = viscous resistance
% RAS Systemic arterial characteristic resistance 0.07
% RCS Systemic capillary resistance 0.63 
% RVS Systemic venous resistance 0.20 
% RAP Pulmonary arterial characteristic resistance 0.01
% RCP Pulmonary capillary resistance 0.055
% RVP Pulmonary venous resistance 0.025
% RRF Right ventricular filling resistance 0.015
% RLF Left ventricular filling resistance 0.015
% Rc Coronary resistance 15
% R_v1 Vascular-interstitial resistance 25

% R_on(1,:) = (pi^2 .* seg_R0 .* (seg_Len).^3)./(Vseg(:,1)'.^2) ;
% u_r=0.32 * exp(2.6*Hct(1))



Ra(1,:) = (pi^2 .* seg_R0 .* (seg_Len).^3)./(Vseg(:,1)'.^2)*viscos_fac*exp(2.6*Hct_start);
La(1,:) = (pi .* (seg_Len).^2 .* seg_L0)./Vseg(:,1)';

%6-29-23 CV ->
% La = inertance of a segment ->? pg 38 in jamal thesis (units: mmHg * sec^2 / ml)
% Ra = resistance of a segment 
% seg_L0 = initial inductance of a segment


% Q_old_fac(2:N_seg,1) =La(1,2:N_seg)'./(La(1,2:N_seg)'+Ra(1,2:N_seg)'.* SecPerBeatPerCycle(1));          
Q_old_fac(2:N_seg,1) =La(1,2:N_seg)'./(La(1,2:N_seg)'+Ra(1,2:N_seg)'.* dt);          

% P_factor(2:N_seg,1) = (La(1,2:N_seg)'+Ra(1,2:N_seg)'.* SecPerBeatPerCycle(1));         
P_factor(2:N_seg,1) = (La(1,2:N_seg)'+Ra(1,2:N_seg)'.* dt);         



% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% --- HR Tracker Variables -------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------


t_heart=1; % Casey added correction variable to keep "track" of stage of elastance curve
tn(1:N,1:4)=0;

% 600 = 60sec/min / minHR * N = 60/50 * 500  = 600 max # of ideces id expect?
max_heart_index=3000;
Left_Ventricle_tracker(1:3,1:max_heart_index)=0;
Left_Ventricle_tracker(1,1)=120;  % In order for stroke volume "minimum" value from CO_min to work, LV vol must be > 0

Right_Ventricle_tracker(1:3,1:max_heart_index)=0; 
Left_Atrium_tracker(1:3,1:max_heart_index)=0; 
Right_Atrium_tracker(1:3,1:max_heart_index)=0; 
R_heart_tracker(1:4,1:max_heart_index)=0;
Vbnch_tracker(1:N_branch,1:max_heart_index)=0;
Pbnch_tracker(1:N_branch,1:max_heart_index)=0;
Qbnch_inp_tracker(1:N_branch,1:max_heart_index)=0;
Qbnch_out_tracker(1:N_branch,1:max_heart_index)=0;
R_brnch_art_tracker(1:max_heart_index,1:N_branch)=0;
R_brnch_vein_tracker(1:max_heart_index,1:N_branch)=0;
Ra_tracker(1:max_heart_index,1:N_seg)=0;
La_tracker(1:max_heart_index,1:N_seg)=0;
Vseg_tracker(1:N_seg,1:max_heart_index)=0;
Pseg_tracker(1:N_seg,1:max_heart_index)=0;
Qseg_tracker(1:N_seg,1:max_heart_index)=0;
Vvein_tracker(1:max_heart_index)=0;
Pvein_tracker(1:max_heart_index)=0;
Qvein_tracker(1:max_heart_index)=0;    
R_pulm_tracker(1:max_heart_index,1:N_pulm)=0;
Vpulm_tracker(1:N_pulm,1:max_heart_index)=0;
Ppulm_tracker(1:N_pulm,1:max_heart_index)=0;
Qpulm_tracker(1:N_pulm,1:max_heart_index)=0;
Qpulm_inp_tracker(1:N_pulm,1:max_heart_index)=0;
Qpulm_venous_cycle_sum(1:3000) = 0;
Qpulm_venous_cycle_ttime(1:N) = 0;
OutofSyncHR = 0;



% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
% --- Initialize Oncotic Pressure and Net Filtration Rate variables -------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------


% Mayo clinic reference interval for total protein in serum: https://www.mayocliniclabs.com/test-catalog/overview/8520#Clinical-and-Interpretive
% > or =1 year: 6.3-7.9 g/dL
% Tietz Textbook of clinical chemistry: pg 349.e26 -> "Methods for
% Analyzing Proteins: Plasma normally contains about 6.5 to 8.5 g/dL
% protein and serum about 4% less. Determination of protein in biologic
% fluids in some respects..."

% pg 349.e29 -> Using these calibration schemes, the total protein
% concentration of plasma obtained from healthy ambulatory adults is
% typically 6.5 to 8.5 g/dL. Serum usually contains a protein concentration
% about 0.3 g/dL less because fibrinogen and other proteins are removed
% during clotting."

% -> No other reference provided that I could find


PlasProtConcentrate_min=6.3 ; 
PlasProtConcentrate_max=7.9 ;
Cpl_tmp = ( (PlasProtConcentrate_max-PlasProtConcentrate_min)*rand + PlasProtConcentrate_min ) ; % 7.3 grams per deciliter???? = 73mg/ml  

% C_I reference interval: 
% https://royalsocietypublishing.org/doi/epdf/10.1098/rspb.1982.0094
% Plasma protein concentraZtions in interstital fluid from human aortas, the royal society
% not the best study but it looks like albumin in the media is ~18+-6
% (which seems closest to value of 20? if im understanding correctly) so:

ISF_ProtConcentrate_min=1.4 ; 
ISF_ProtConcentrate_max=2.6 ;
C_I_tmp = ( (ISF_ProtConcentrate_max-ISF_ProtConcentrate_min)*rand + ISF_ProtConcentrate_min ) ;   

% ------ comment out to randomize ----------
if StochasticRun==0
    Cpl_tmp=7.3;  % gr/dl -> plasma colloids concentration
    C_I_tmp=2.0;  % gr/dl -> Interstitial colloids concentration
end
% ------ comment out to randomize ----------

C_I_body(1:N) = (ugtog/dLtouL) * C_I_tmp; % in ug/ul
Cpl_body(1:N) = (ugtog/dLtouL) * Cpl_tmp; % in ug/ul

  % --> In jamals thesis: The mass concentration of colloids in the interstitial space was assumed to be fixed and equals 2 gr in normal condition
  % Pprot_pl(1:N)=0.2274*(Cpl(1).^2)+2.1755*Cpl(1); % Oncotic pressure from protein in plasma -> in Jamal script initially ~27.9, unit: mmHg ?
  % Pprot_I(1:N)=0.2274*(C_I(1).^2)+2.1755*C_I(1); % Oncotic pressure from proteins in interstitial space
  
  % ----- original Jamal 2015 ---------------------------------------------------------------
  % Jamal's P_I (derived from Boyers, G., et al. 1972.) to ISF_P (derived from Himeno et al. 2015)
  % P_I(1)=2.5e-3*V_I(1)-37; %original -37 % pressure of interstitialspace - eq 4 in 2014 paper
  % -------------------------------------------------------------------------------------------

  %   RelativeISF=V_I(1)/V_ISF_initial;
  %   % ISF_P(1) = -3.139*exp((1-(RelativeISF))/0.12) + 3.61*(RelativeISF) - (5.6964) ; 
  %   % ISF_P(1) = -3.139*exp((1-V_I(1)/V_ISF_initial)/0.12) + 3.61*(V_I(1)/V_ISF_initial) - (5.6964) ; 
  %   % BaseLine_Jlymph = SecPerBeatPerCycle(1) * scaling_fact * (1/ (0.06 * exp(ISF_P(1)/2.16) + 0.015 * exp(ISF_P(1)/4.5) ) ) * (1/(cap_length*10)) ; 
  %   BaseLine_Jlymph = dt * scaling_fact * (1/ (0.06 * exp(-ISF_P(1)/2.16) + 0.015 * exp(ISF_P(1)/4.5) ) ) * (1/(cap_length*10)) ; 
  % 
  %   J_lymph(1) = scaling_fact * (1/ (0.06 * exp(-ISF_P(1)/2.16) + 0.015 * exp(ISF_P(1)/4.5) ) ) * (1/(cap_length*10)) ; 
  % % J_lymph(1) = scaling_fact * (1/ (0.06 * exp(ISF_P(1)/2.16) + 0.015 * exp(ISF_P(1)/4.5) ) ) ; 


  % fix typo - 9/1/26
    RelativeISF = V_I(1)/V_ISF_initial;
    One_Minus_Rel_ISF = 1-(RelativeISF);
    ISF_P(1) = -3.139*exp(One_Minus_Rel_ISF/0.12) + 3.61*(RelativeISF) - (5.6964) ;
    ISF_P_init = ISF_P(1);
    
    % ******************************************************************
    % ** Himeno et. al 2016, eq. 12 DOES NOT have a negative sign before
    % -ISF_P. However revieweing Taylor et al., 1973 (The Interaction between Intracapillary and Tissue Forces
    % in the Overall Regulation of Interstitial Fluid Volume) ---> Fig. 5
    % does not match the Himeno equation.In fact you need a negative ISF_P
    % to get the 2 relative ISF at a max of Pt ~0-2. This has been
    % addressed in our methods and is now included as an additional
    % supplemental figure.
    % We are also unable to get the asymptotic look of this curve as shown in
    % Taylor et al. 1973. So we are institutitng a clamp on this so that we
    % match this curve exactly.
    % ******************************************************************
    denom = 0.06 * exp(-ISF_P(1)/2.16) + 0.015 * exp(ISF_P(1)/4.5);
    BaseLine_Jlymph = dt * scaling_fact * (1/denom) * (1/(cap_length*10)) ; 
    J_lymph(1) = scaling_fact * (1/denom) * (1/(cap_length*10)) ; 
    J_lymph_forRel_Lymph = J_lymph(1); 


  % For readability

  % End_firstvalueinitialization_module = toc ;


 % --------------------------------------------------------------------
 % --------------------------------------------------------------------
 %% ---- Module: Interstitial Fluid Regulation per Himeno et al., 2016 ----------
 % --------------------------------------------------------------------
 % --------------------------------------------------------------------

 % Constant values obtained from Table 2, added "_onc" suffix to
 % differentiate values derived from Jamal 2015 vs. Himeno 2016

capillary_segments_oncotic=50; % -> Capillary and tissue axial divisions from Jamal 2015 table 1
cap_seg_onc_indx = 1:capillary_segments_oncotic;
cap_seg_onc_indx_pos2 = 2:capillary_segments_oncotic;
NFR_body(1:N)=0;
Cpl_onc_numerator(1:N)=0;
Total_blood_protein(1:N)=0;
Protein_frm_plas_in_Plasma_unit(1:N)=0;
Protein_frm_plas_in_RBC_unit(1:N)=0;
Protein_frm_plas_in_PLT_unit(1:N)=0;
Protein_from_CCT(1:N)=0;
Protein_from_wholeblood(1:N)=0;
Protein_lost_bleeding(1:N)=0;

Total_blood_protein_sum(1:duration)=0;
Protein_fromPlasma_sum(1:duration)=0;
Protein_fromRBC_sum(1:duration)=0;
Protein_fromPlt_sum(1:duration)=0;
Total_blood_protein_lost(1:duration)=0;

% Capillary, tissue cylinder length from Jamal 2105 table 1 ia 0.03 cm
% Himeno 2016: eq uses 0.6 mm 
% cap_length=0.03; % in cm
cap_length_onc_mm=cap_length*cmtomm; % defined in mm in Himeno 2015

% r_capillary(1:start_bleed) =3.24e-4; % -> Capillary radius in cm from Jamal 2015 table 1
% r_capillary=0.004 ; -> % mm in Himeno
r_capillary_onc(1:duration)=0 ;
r_capillary_onc(1) = r_capillary(1)*cmtomm; %r_cap_on in mm

% Calculate the length of step size along the capillary (in mm) 
deltax = ((cap_length_onc_mm)/capillary_segments_oncotic) ;
axial_distance=deltax:deltax:(cap_length_onc_mm); % matrix to index along a capillary

% Gp: Protein permeability of large pore system 
% Gp = 1.13e-11 ; % -> ul/ms/mm == ml * s^-1 * mm^-1
% Gp = 1.13e-11*sectoms ; % -> ul/ms/mm == ul * s^-1 * mm^-1
Gp = 1.13e-11*dt*sectoms ; % -> ul/ms/mm == ul * s^-1 * mm^-1
% Gp = 1.13e-8*dt*sectoms ; % -> ul/ms/mm == ul * s^-1 * mm^-1
% Gp = 1.13e-14*dt*sectoms ; % -> ul/ms/mm == ul * s^-1 * mm^-1
Gp_start = Gp;
Gp_track(1:duration) = Gp;

% Contamination ratio of protein in the serum filtrate -> unitless
R_ContaminRatio=0.01555 ; 	
% R_ContaminRatio=100*0.01555 ; 	
% R_ContaminRatio=1000*0.01555 ; 	
% R_ContaminRatio=2500*0.01555 ; 	
% R_ContaminRatio=5000*0.01555 ; 	
% R_ContaminRatio=(1/10000)*0.01555 ; 	
% R_ContaminRatio=(1/100)*0.01555 ; 	

% VelocityCapBloodFlow(1:duration)=0 ; 
% VelocityCapBloodFlow(1:equilibrationA) = 1e-3 ; %mm/ms from table2 in Himeno 2016
% cmtomm*(7.7e-9)/(pi*(0.03)^2)
% cmtomm*Qb(1) / (pi * (r_capillary(1)^2))
% 10*7.7e-9 / (pi*3.2e-4^2)
% VelocityCapBloodFlow(1:equilibrationA) = 0.2335 ; %converted from Jamal's 7.7e-9 ml/S -> would be ~2 mm/s
% VelocityCapBloodFlow(1:duration) = 1e-3 * sectoms ; %mm/ms -> converted

v_capillary_cmPersec = Qb(1) / (pi * (r_capillary(1)^2)) ; % cm/sec
v_capillary_mmPersec = (cmtomm) * v_capillary_cmPersec ;
% v_capillary_mmPersec = dt*(cmtomm) * v_capillary_cmPersec ;

% Originally Volume of capillary defined as:
% Volume_capillary(1) = 3.02e10-5 ; 
% Volume_capillary should change over time -> Radius of the capillary
% changes -> R_bleed changes -> R_bleed function of MAP, Pvein, and CO
% volume of a cylinder = pi * r^2 * h
Volume_capillary(1:duration)=0 ;
Volume_capillary(1) = pi * (cap_length_onc_mm) * (r_capillary_onc(1))^2 ; % in ul (or mm^3)

% Serum conductivity (K) in Himeno 2016
% K = permeability of the capilary -> originally: (ul / ms / mmHg / mm ) 
% In our script: ul * s^-1 * mmHg^-1 * mm^-1
% Volume_capillary -> ul; VelocityCapBloodFlow -> converted to mm/s ; cap_length_onc_mm -> mm
K_CapPerm(1:N)=0 ;
K_CapPerm_avg(1:duration)=0 ;
AmntPlasmFiltered = (1/200);
AmntPlasmFiltered_start = AmntPlasmFiltered;
AmntPlsFilt_track(1,duration) = AmntPlasmFiltered_start;

% ---------------------------------------------------------------
% Endotheliopathy of Trauma: cumulative injury state
% E accumulates with shock exposure (shock index above threshold),
% saturates at 1, and recovers ~100x more slowly than it forms.
% E then scales hydraulic conductivity and protein permeability.
% ---------------------------------------------------------------
EoT_SI_thresh = 0.9 ;      % shock index below which no shedding occurs
EoT_k_on      = 2.0e-4 ;   % shedding rate  (per unit dose per second)
EoT_k_off     = 2.0e-6 ;   % recovery rate  (per second)
EoT_gain_K    = 2.5 ;      % fold-increase in AmntPlasmFiltered at E = 1
EoT_gain_Gp   = 4.0 ;      % fold-increase in Gp at E = 1
EoT_gain_vaso = 0.25 ;     % fractional DROP in arterial resistance at E = 1

EoT_state = 0 ;
EoT_R_art_factor = 1 ;     % must default to 1: flows module runs before equilibrationC
EoT_state_track(1:duration) = 0 ;
EoT_vaso_track(1:duration)  = 1 ;

% K_CapPerm(1) = ((Volume_capillary(1) * (1-Hct(1)) * 1/200) / ( ((cap_length_onc_mm)/(2*VelocityCapBloodFlow(1))) * 8)) * (2/(cap_length_onc_mm)) ;
% K_CapPerm(1) = ((Volume_capillary(1) * (1-Hct(1)) * 1/200) / ( ((cap_length_onc_mm)/(2*v_capillary_mmPersec)) * 8)) * (2/(cap_length_onc_mm)) ;
% K_CapPerm(1) = dt* ((Volume_capillary(1) * (1-Hct(1)) * 1/200) / ( ((cap_length_onc_mm)/(2*v_capillary_mmPersec)) * 8)) * (2/(cap_length_onc_mm)) ;
K_CapPerm(1) = dt* ((Volume_capillary(1) * (1-Hct(1)) * AmntPlasmFiltered) / ( ((cap_length_onc_mm)/(2*v_capillary_mmPersec)) * 8)) * (2/(cap_length_onc_mm)) ;

Volume_capillary_ml(1:N)=0  ; % in ml
Volume_capillary_ml(1) = pi * (cap_length) * (r_capillary(1))^2 ;
% K_CapPerm_mlPersecmmHgcm(1:N)=0;
% K_CapPerm_mlPersecmmHgcm(1) = ( (Volume_capillary_ml(1) * (1-Hct(1)) * 1/(200)) / ( ((cap_length)/(2*v_capillary_mmPersec)) * 8)) * (2/(cap_length)) ;

% Himeno: K(1) ~ 1.26 × 10e10 μL/mmHg/ms/mm
% Converted Volume -> ul; VelocityCapBloodFlow -> converted to s ; cap_length_onc_mm -> mm
% K(1) = 1.7112e-07 ul/mmHg/s/mm | 1.7112e-10 μL/mmHg/ms/mm
% ( (3.02e-5 * (1-0.4) * 1/(200) / ( ((0.6)/(2*1e-3)) * 8) )*(2/(0.6))

% !!!!!!!! --------------------
% !!!!!!!! --------------------
% !!!!!!!! --------------------
% !!!!!!!
% -> I couldn't figure out why my jvc is so much larger. It seems
% like jvc for himeno values would be ~7.35e-10 -> convert to s = 7.35e-7
% My inital vpl_axial(1,1): ~2e-07
% initial vpl_axial Himeno in table 2: 3.02 × 10−5 -> but shouldn't it be 3e-5/60 = 5e-7 ????
% So then in himeno -> jvc ~1000x smaller than Vpl which makes sense
% If convert to seconds, del_vpl_axial -> units don't seem to match up,
%     assuming Vplxi-1 = vol.cap / segments -> delVpl_axial = dt * jvc
%     jcv
% 
% !!!!!!!! --------------------
% !!!!!!!! --------------------

% ----------------------------------------------------------------------
% ---------- Initialize segments along the capillary -------------------
% ----------------------------------------------------------------------

% initial volume of axial segment is evenly divided among all segments
Vpl_axial(1:N,1:capillary_segments_oncotic)=0 ;
Vpl_axial(1,1:capillary_segments_oncotic) = Volume_capillary(1)*(1/capillary_segments_oncotic) ;
Vpl_axial_avg(1:duration, 1:capillary_segments_oncotic)= 0 ;

% Amount of protein will initially be constant -> no protein going through pore
% Assuming at a macro level arterial blood protein concentration is ~60-80mg/mL
% This consitent with Jamal's initial condition that: Cpl(1) = 7.3 g/dl
qpl(1:N,1:capillary_segments_oncotic)= 0 ;
% qpl(1,1:capillary_segments_oncotic) = (Cpl_onc(1)*ugtog/dLtouL)*(Vpl_axial(1,1:capillary_segments_oncotic));  % ug/mm
qpl(1,1:capillary_segments_oncotic) = Cpl_body(1)*(Vpl_axial(1,1:capillary_segments_oncotic));  % ug/mm
% qpl(1) = ~1.4440e-05 ug in one axial segment
qpl_avg(1:duration, 1:capillary_segments_oncotic)= 0 ;

EffectivePressure_axial_avg(1:duration,1:capillary_segments_oncotic)=0;
plasma_axial_hydrostatic_press_avg(1:duration,1:capillary_segments_oncotic)=0;
ISF_P_avg(1:duration)=0;
Pprot_pl_axial_avg(1:duration,1:capillary_segments_oncotic)=0;
Pprot_I_onc_avg(1:duration)=0;
Mean_EffectivePressure_avg(1:duration)=0; % mean of the capillary (i.e. 1 axial distance)
Cpl_axial_avg(1:duration,1:capillary_segments_oncotic)= 0 ; % mg/dl


% ------ del_XX = change in XX over time ------------
del_qpl(1:N, 1:capillary_segments_oncotic)=0;
del_Q_ISF(1:N)=0;
del_Vpl_axial(1:N, 1:capillary_segments_oncotic)=0 ;
% -------------------------------------------------------

V_ISF_onc_avg(1:duration)=0;
V_ISF_onc(1:N)=0;
V_I_body(1:N)=0;

% r_tissue=3.25e-3; % -> Tissue cylinder radius from Jamal 2015 table 1
V_ISF_onc(1) = (cap_length_onc_mm*mmtoum)*pi*((((r_tissue*cmtoum)/1000)^2)- (r_capillary_onc(1))^2)*0.11 ;
% V0_ISF_onc = 600*pi*(((18/1000)^2)- (r_capillary_onc(1))^2)*0.11 ;
% V0_ISF_onc = 600*pi*((18/1000)^2 - (4/1000)^2)*0.11 ;
% V0_ISF_onc = 600*pi*((0.018)^2 - (0.004)^2)*0.11 ;
% 18 comes from radius of "most perfused" krogh cylinder = 18um
% I think the Himeno values given in the paper are wrong...
% 18um=0.018 mm | 4um=0.004 mm -> V0_ISF=0.063862 mm3=0.06ul

V0_ISF_onc_initial=V_ISF_onc(1);

% VISF_cap_ratio = (V_ISF_initial*uLtomL) / (V0_ISF_onc) ;
RelativeISF_onc = (V_ISF_onc(1)) / (V0_ISF_onc_initial) ;


% ----------------------------------------------------
% -------- Estimate the number of capillaries -------
% ----------------------------------------------------

% In order to account for when a patient bleeds/recieves blood products I
% need to convert the microcirculation volume to volume shifts at the macro
% level. My thought was to estimate the number of capillaries and then
% extrapolate the volume shifts from that

% https://pmc.ncbi.nlm.nih.gov/articles/PMC2759278/
% Reference for speed in LAD, RCA
% https://pressbooks.bccampus.ca/collegephysics/chapter/flow-rate-and-its-relation-to-velocity/
% Aorta is 5L/min
% One method is to approximate the total area of capillaries using n1*AV=n2*AV and what we know about 
% the speed of blood flow. ex:
% https://pressbooks.bccampus.ca/collegephysics/chapter/flow-rate-and-its-relation-to-velocity/
% So assuming:
% Blood flow speed through the Aorta is about 0.4 m/s (other reference
% said: 5L/min a bit more, so converting this: 5000*(0.012)^2 -> i get a speed of 2.26 m/min -> 0.37m/s
% Aortic radius is 0.012 meters | 1.2cm

% numberofCapillaries = (0.012^2)*(0.4)/((VelocityCapBloodFlow(1))*(r_capillary(1)/100)^2) ;
numberofCapillaries = (0.012^2)*(0.4)/((v_capillary_mmPersec/mmtom)*(r_capillary(1)/cmtom)^2) ;
% numberofCapillaries = (1/10) * (0.012^2)*(0.4)/((v_capillary_mmPersec/mmtom)*(r_capillary(1)/cmtom)^2) ;
% numberofCapillaries = (1/100) * (0.012^2)*(0.4)/((v_capillary_mmPersec/mmtom)*(r_capillary(1)/cmtom)^2) ;
% numberofCapillaries = (0.012^2)*(0.4)/((1/mmtom)*(r_capillary(1)/cmtom)^2) ;
% maybe the most "accepted" method for this calculation???

jvpl(1:duration,1:capillary_segments_oncotic)=0 ; % μL/ms/mm
Jvpl(1:duration)=0; % 

% delta_P_cap(1:duration)=0;
% Volumetric_Flow_rate(1:duration)=0;

% --------------
% ------ ISF protein amount (ug) and Oncotic pressure (mmHg) calculations ---------
% --------------
% Assuming at a macro level ISF protein concentration is ~2.0 gr/dL 
% C_I(1)=2.0; %gr/ml -> Interstitial colloids concentration
Q_ISF(1:N)=0 ; % ug
Q_ISF(1) = C_I_body(1) * (V_ISF_initial*uLtomL) ; % ug
Q_ISF_avg(1:duration)=0 ; % ug

% Assuming at a macro level ISF protein concentration is 2.0
Pprot_I_onc(1:duration)=0 ;
Pprot_I_onc(1)= 0.157 * (Q_ISF(1))/(V_ISF_initial*uLtomL) + ( 3.2e-3 * (Q_ISF(1)/(V_ISF_initial*uLtomL))^2 ); % plasma oncotic pressure 
% Pprot_I_onc(1)= 0.157 * (C_I_onc(1)*ugtog/dLtouL) + ( 3.2e-3 * (C_I_onc(1)*ugtog/dLtouL)^2 ); % plasma oncotic pressure 

% --------------
% ------End of ISF calculations --------
% --------------

% Initialize Protein Concentration along the capillary (assume constant throughout blood)
Cpl_axial(1:N,1:capillary_segments_oncotic)= 0 ; % mg/dl

% Initialize Protein Concentration along the capillary (assume constant throughout blood)
Pprot_pl_axial(1:N,1:capillary_segments_oncotic)= 0 ; % plasma oncotic pressure 

% Initiialize ppl, jvC, and jqc
% units: mmHg
plasma_axial_hydrostatic_press(1:N, 1:capillary_segments_oncotic)=0 ;

EffectivePressure_axial(1:N,1:capillary_segments_oncotic)=0;

% jvC -> Transcapillary fluid flux at axial position (xi) and time (t)
% original units: μL/ms/mm
jvC(1:N,1:capillary_segments_oncotic)= 0 ; % units of jvC -> μL/ms/mm -> K converted to ul/mmHg/s/mm -> jvC now μL/s/mm

% Protein flux carried by large pore system by diffusion and fluid convection at axial position (xi) and time (t)
% μg/ms/mm
jqc(1:N,1:capillary_segments_oncotic)= 0 ; % plasma oncotic pressure 

Average_fluid_flux_perCapLength_JvC(1:N)=0;
Tot_transcap_fluid_flux_JvC_avg(1:duration)=0;

% ---------------------------------------------------------------------
% Calculations for the Protein concentration, plasma oncotic pressure, hydrostatic pressure
% and flows through the axial positions along the capillary
% ---------------------------------------------------------------------
for i=1:capillary_segments_oncotic
    Cpl_axial(1,1:capillary_segments_oncotic) = qpl(1,i) / Vpl_axial(1,i) ; % ug/ul
    Pprot_pl_axial(1,i)= 0.157 * (qpl(1,i)/Vpl_axial(1,i)) + ( 3.2e-3 * (qpl(1,i)/Vpl_axial(1,i)) ^2 ); % plasma oncotic pressure 
    plasma_axial_hydrostatic_press(1,i) = Pbnch_tot(1) + (Pvein(1)-Pbnch_tot(1))*axial_distance(i)/(cap_length_onc_mm) ;
    % From Himeno at time t=1: (25+(15-25)*0.01/0.6) = 24.8

    % units of jvC -> μL/ms/mm -> K converted to ul/mmHg/s/mm -> jvC now μL*s^-1*mm^-1
    jvC(1,i) = K_CapPerm(1) * ( (plasma_axial_hydrostatic_press(1,i)-ISF_P(1)) - (Pprot_pl_axial(1,i) - Pprot_I_onc(1)) ) ;
    % From Himeno at time t=1: 1.26 × 10−10 * (25+(15-25)*0.01/0.6) - (-3)) - (25 - 3)
    % 25+(-10)*0.0166 +3 - (22)
    % 25-0.16+3-22
    % 1.26e-10*5.84
    % jvc Himeno ~7.35e-10 -> convert to s = 7.35e-7
    % inital vpl_axial(1,1): 5.0265e-07
    % initial vpl_axial Himeno: 3.02 × 10−5 -> shouldn't it be 3e-5/60 = 5e-7 ????
    % 
    
    if jvC(1,i) < 0
    % Reabsorption
        jqc(1,i) = Gp * (Cpl_axial(1,i) - C_I_body(1)) + jvC(1,i) * C_I_body(1) * R_ContaminRatio ; % reabsorption
    elseif jvC(1,i) > 0
    % Filtration:
        jqc(1,i) = Gp * (Cpl_axial(1,i) - C_I_body(1)) + jvC(1,i) * Cpl_axial(1,i) * R_ContaminRatio ; % reabsorption
        %using Gp and K in ms -> get 1.23e-9
    end
    % Himeno initial value of jqc:
    % 1e-11 * (70 - (20)) + 7e-10 *70 * 0.015
    % 1.23e-9

    % jvpl(1,i) = (Vpl_axial(1,i) / deltax) * VelocityCapBloodFlow(1) * (1/cap_length_onc_mm) ;
    jvpl(1,i) = (Vpl_axial(1,i) / deltax) * v_capillary_mmPersec * (1/cap_length_onc_mm) ;
end

Jvpl(1) = (1/(cap_length_onc_mm))*sum((jvpl(1,1:capillary_segments_oncotic)*deltax),2) ;



% Calculate JqC -> the integrated flux for proteins across the
% capillary membrane (μg/ms/mm)
JqC(1:duration)=0 ;
JqC_avg(1:duration)=0 ;

JqLF(1:duration)=0 ;
JqLF_avg(1:duration)=0 ;

FluidConvectionTmp = jqc(1,1:capillary_segments_oncotic)*deltax ; % Used in ISF
% Fluid convection across capillary membrane
% Sum by capillary segment (across the horizontal)
% JqC(1) = (1/(cap_length_onc_mm)) * sum(FluidConvectionTmp(:,2)) ; 
JqC(1) = (1/(cap_length_onc_mm)) * sum(FluidConvectionTmp(2:end)) ; 

JqLF(1) = J_lymph(1) * C_I_body(1) ; % flux of protein  = flow rate * concentration

% End_oncoticpress_module = toc ;


 % --------------------------------------------------------
 % --------- Casey added Blood Viscosity module -----------
 % --------------------------------------------------------

% Based off Pries et al. 1992 (Blood viscosity in tube flow: dependence on
% diameter and hematocrit) equation #7
% https://journals.physiology.org/doi/abs/10.1152/ajpheart.1992.263.6.H1770

 % r_capillary = 3.24e10-4 cm
 % (r_capillary*2) * 10e4 = 3.24e2 = 648um

 % D = tube diameter
 CapillaryDiameter_um = (r_capillary(1)*2) * 10000; %Capillary diameter in micrometers
 viscfacrel45 = 220 * exp(-1.3*CapillaryDiameter_um) + 3.2 - 2.44*exp(-0.06 * CapillaryDiameter_um^(0.645) ) ;
 Cvar = (0.8 + exp(-0.075*CapillaryDiameter_um) ) * (-1 + ( 1/(1 + (10^-11)*CapillaryDiameter_um^12 ) ) ) + ( 1/(1 + (10^-11)*CapillaryDiameter_um^12 ) ) ; % D in micrometers -> D = tube diameters  between 10-1000um
 viscfactrel = 1 + (viscfacrel45 - 1) * ( ( (1-Hct_start)^Cvar - 1) / ( (1-Hct_start)^Cvar - 1) ) ;
 relative_apparent_viscosity = viscos_fac*viscfactrel;

 u_r_avg(1:duration)=0;

 % ------------------------------------------------------
 % ----- End of Casey added Blood Viscosity module ------
 % ------------------------------------------------------

  
% -------------------------------------------------------
% -------------------------------------------------------
% ----------- segment_center.m module ---------------------
% -------------------------------------------------------
% -------------------------------------------------------
% https://www.techtarget.com/whatis/definition/admittance-Y#:~:text=Admittance%20(symbolized%20Y%20)%20is%20an,a%20complex%20circuit%20or%20system.
% admittance is "Y"
% Conductance is "G"
% https://www.calculatorschool.com/Electric/ElectricalAdmittance.aspx
% Z = R + jX -> Z = impedence, X is reactance, j is imaginary part
% http://hyperphysics.phy-astr.gsu.edu/hbase/electric/imped.html#c1
% pure resistor: Z = R -> so i guess that is why we say 1/R = admittance

% ------------
% ------------
% Very helpful visual review w/ impedence/cappcaitance/admitance equations of different combinations of
% resistors and capcitors
% https://www.rfcafe.com/references/electrical/impedance-admittance-formulas-rlc.htm

% ------------
% ------------

Arterial_PO2(1:duration) = 0 ;
Arterial_PO2(1:equilibrationA) = 100 ;

Cap_O2_conc(1:capillary_segments,1:N+1)=0;
PO2_consmp(1:t_elem,1:N)=0;

Cap_O2_conc_avg(1:N)=0;
PO2_cell_sum(1:N)=0;

Cap_O2_conc(:,1:3) = alpha_c * Arterial_PO2(1) + Hct(1)*(MCHC(1)/100)*O2_Hb * Adair_table(Arterial_PO2(1)) ;

Cap_O2_conc_start = Cap_O2_conc(1,1); % unit: mlO2 / ml


% Allocation of matrices
r_center(1:t_elem)=0; % radius from center
t_seg_vol(1:t_elem)=0; % tissue cylinder volumer "box" in 
y_dn(1:t_elem)=0; 
y_up(1:t_elem)=0;

% y_dn/up used in "Radial resistances modified by considering tissue/cells"
% multiplied as "t_vol_factor" * 1/(radial_res/2)^2 w/ radial_res = outward step between capillary and tissue
% t_vol_factor = tissue oxygen diffusion constant * tissue oxygen solubility * tissue volume
% t_vol_factor = amount of O2 diffusion w/ 1 segment of tissue volume

y_R(1:t_elem)=0;
R_L_R(1:t_elem)=0; %resistor in diagram left or right, maybe figure 3.2?
R_d_u(1:t_elem)=0; % resistor diagram -> "d" = "down", "u" = up
Cijt_tissue_capacitance(1:t_elem)=0;
Y_Cdt(1:t_elem, 1:t_elem,1:N)=0;
Y(1:t_elem,1:t_elem)=0;
g_L_R(1:t_elem)=0;
g_d_u(1:t_elem)=0;
% tissue_segments vector

tissue_pO2(1:t_elem,1:N)=0;

% ----- original -----
tissue_pO2(1:t_elem,1)=40; % changes end point at the venous end of capillary
% ----- original -----

PO2_Astrt = 99.7; % changes O2 start point at arterial end
PO2_avg_plot(1:duration)=0 ; 
PO2_avg_plot(1:equilibrationA)=PO2_Astrt; 
PO2_FinalShellavg_plot(1:duration)=0 ; 
PO2_FinalShellavg_plot(1:equilibrationA) = sum(tissue_pO2(t_elem-capillary_segments:t_elem,1)) / capillary_segments ; % O2 module run 1x/60cycles

% ----------------
% ----------------
% Pulmonary Circuit
% ----------------
% ----------------

% pulm_tissue_layers=10;
pulm_tissue_layers=3;
pulm_capillary_segments=50;
pulm_t_elem = pulm_tissue_layers*pulm_capillary_segments;
pulm_cap_length=0.03;
pulm_r_tissue=3.25e-3; % -> Tissue cylinder radius from Jamal 2015 table 1
pulm_r_capillary(1:duration)=3.24e-4; % -> Capillary radius from Jamal 2015 table 1
pulm_multip(1:pulm_t_elem)=0;

pulm_PO2(1:pulm_t_elem,1:N)=0;
pulm_PO2(1:pulm_t_elem,1)=99.7;
% Tissue element 450 to 500 should be constant as this is "exposed" to
% atmosphere
AlveolarAtmosphereRadialShell = pulm_t_elem-pulm_capillary_segments; % should be tissue element 450
pulm_PO2(AlveolarAtmosphereRadialShell:pulm_t_elem,1) =  104 ; 
% Atmospheric_PO2(1:pulm_t_elem,1)=99.7; % according to: https://www.ncbi.nlm.nih.gov/books/NBK493219/#:~:text=At%20sea%20level%20without%20supplemented,40%20%2F%200.8%20%3D%2099.7%20mm%20Hg

Venous_PO2(1:duration)=0 ;
Venous_PO2(1:equilibrationA)=40 ;
% Venous O2 of 40 citation from:
% https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6420699/#b20 --> which cites
% Mah KK, Cheng HM. Learn Teach Tools Basic Clin Respir Physiol [Internet] Springer; 2015. 
% Diffusion, blood O2, CO2 content and transport

pulm_PO2_consmp             = zeros(pulm_t_elem,N);
pulm_PO2_consmp_sub         = zeros(pulm_t_elem,1);
pulm_Cap_O2_conct_gradient  = zeros(pulm_capillary_segments,N) ;
pulm_Flow_Towards_AxialUnit = zeros(pulm_capillary_segments,N);
pulm_Flow_Away_AxialUnit    = zeros(pulm_capillary_segments,N);

pulm_Cap_O2_conc(1:pulm_capillary_segments,1:N+1)=0;
% pulm_PO2_consmp=0;
pulm_Cap_O2_conc(:,1:3) = alpha_c * Venous_PO2(1) + Hct(1)*(MCHC(1)/100)*O2_Hb * Adair_table(Venous_PO2(1)) ;

pulm_K_t_tot_dt(1:N)=0;

% CV: Initialize pressure in the capillary as "cap_press" along position
pulm_cap_press(1:pulm_capillary_segments,1:N)=0;
pulm_SaO2(1:pulm_capillary_segments,1:N)=0;

% --------------------------------------------------------
% -------- 9/6/26: Change Initialization of pulm_cap_press ------

% for x=1:pulm_capillary_segments
%         pulm_SaO2(x,1) = (pulm_Cap_O2_conc(x,1) - alpha_c * Venous_PO2(1)) / (Hct(1)*(MCHC(1)/100) * O2_Hb) ; %hemoglobin oxygen saturation curve
%         % --- using PO2 ------
%         pulm_SaO2_clamped = min(max(pulm_SaO2(x,1), 0), S_max_fit_150);
%         pulm_cap_press(x,1) = fzero(@(pO2) SaO2_pred(pO2) - pulm_SaO2_clamped, [0,S_max_fit_150]);
% end

Hb_cap = Hct(1)*(MCHC(1)/100)*O2_Hb;
O2_content_tbl = alpha_c*pO2_grid_content+Hb_cap*SaO2_pred_grid;
pulm_Cap_O2_conc_clamped = min(max(pulm_Cap_O2_conc(1:pulm_capillary_segments,1),O2_content_tbl(1)),O2_content_tbl(end));
pulm_cap_press(1:pulm_capillary_segments,1) = interp1(O2_content_tbl,pO2_grid_content,pulm_Cap_O2_conc_clamped,'linear');
pulm_SaO2(1:pulm_capillary_segments,1) = SaO2_pred(pulm_cap_press(1:pulm_capillary_segments,1));

% --------------------------------------------------------
% -------- Change Initialization of pulm_cap_press ------


% ---- Alveolus/Alveolar Cylinder ---------
pulm_PO2_avg_plot(1:duration)=0 ; 
pulm_PO2_FinalShellavg_plot(1:duration)=0 ; 
pulm_PO2_consmp_cycle(1:duration)=0 ; 
pulm_CapPress_Avg_cycle(1:duration)=0 ; 
pulm_SaO2_avg_Cycle(1:duration)=0 ; 


% ----------------------------------------------------------------
% Pulmonary Circuit Geometric Values and Admittance matrix
% ----------------------------------------------------------------

%----- Computation of tissue geometric values ------------
pulm_tissue_volume = pi*(pulm_r_tissue^2-pulm_r_capillary(1)^2)*cap_length;
pulm_axial_res = pulm_cap_length/pulm_capillary_segments; % "axial resolution" 

% radial_res = step-size outward between capillary and tissue
pulm_radial_res = (pulm_r_tissue- pulm_r_capillary(1))/pulm_tissue_layers; % 10 tissue layers

pulm_r_pos = pulm_r_capillary(1) : pulm_radial_res : pulm_r_tissue; % 10 concentric circles from radius of capillary to radius of tissue
pulm_c_seg_vol = pi * pulm_r_capillary(1)^2 * pulm_radial_res; % radius of a capillary segment volume

pulm_t_seg_vol(1:pulm_t_elem)=0;
pulm_Cijt_tissue_capacitance(1:pulm_t_elem)=0;
%----- Computation of tissue geometric values ------------

for j = 1:pulm_tissue_layers
  for i = 1+pulm_capillary_segments*(j-1): j*pulm_capillary_segments
   pulm_t_seg_vol(i) = pi * (pulm_r_pos(j+1)^2-pulm_r_pos(j)^2)*pulm_axial_res; %CV: in cm^3
  end    
end

% Computation of Pulmonary segment capacitance
for j = 1: pulm_tissue_layers
  for i = 1+pulm_capillary_segments*(j-1): j*pulm_capillary_segments
   % pulm_Cijt_tissue_capacitance(i) = PO2_t_solubility * pulm_t_seg_vol(i); % tissue capacitance
   pulm_Cijt_tissue_capacitance(i) = pulm_PO2_tissue_solubility * pulm_t_seg_vol(i); % tissue capacitance
  end    
end

% --- k_t -> Mass transfer coefficient ----- 4.4e-6 mlO2/(cm^2 s mmHg)
pulm_K_t_tot_dt(1)=(1.21-4.3*Hct(1)+23.6*(Hct(1))^2)*1e-6; %4.4e-6 %original;

% g_cap is mass transfer (g_cap_total) along one "volume" slice of tissue from axial_res
pulm_g_cap = pulm_K_t_tot_dt(1)*2*pi*pulm_r_capillary(1)*pulm_axial_res; %4.4e-6*2*pi*r_capillary*axial_res;%original
pulm_R_up_capil(1:capillary_segments) = 1/(pulm_g_cap);
% R_up_capil units of: nlO2e-1 * s* mmHg)


pulm_Y_Cdt(1:pulm_t_elem,1:pulm_t_elem,1:N)=0;
pulm_Y(1:pulm_t_elem,1:pulm_t_elem)=0;
pulm_g_L_R(1:pulm_t_elem)=0;
pulm_g_d_u(1:pulm_t_elem)=0;

[pulm_Y, pulm_Y_Cdt, pulm_g_L_R, pulm_g_d_u] = AdmittanceMatrixInitialization_d1( ...
    pulm_Y, pulm_Y_Cdt, ...
    pulm_r_capillary, pulm_axial_res, ...
    pulm_t_elem, pulm_capillary_segments, pulm_tissue_layers,...
    pulm_R_up_capil, pulm_Cijt_tissue_capacitance, ...
    pulm_tissue_volume, pulm_radial_res, pulm_r_pos, pulm_c_seg_vol, ...
    pulm_PO2_tissue_Diffusion, pulm_PO2_tissue_solubility, secperbeat, N);

% ----------------
% ----------------
% Pulmonary Circuit
% ----------------
% ----------------


% --- k_t -> Mass transfer coefficient ----- 4.4e-6 mlO2/(cm^2 s mmHg)
% JNS: kcap = 1.21 − 4.38H + 23.6H2 (nlO2s−1mmHg−1cm−2) Ref: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3057578/ [Eq 5]
K_t_tot_dt(1:N)=0; %CASEY COMMENTED THIS OUT g_cap_tot(1)=3.8870e-006;
K_t_tot_avg(1:duration)=0;
K_t_tot_avg(1:equilibrationA)=(1.21-4.3*Hct_start+23.6*(Hct_start)^2)*1e-6; %4.4e-6 %original;
K_t_tot_dt(1)=K_t_tot_avg(1);

%---Computation of tissue geometric values
tissue_volume = pi*(r_tissue^2-r_capillary(1)^2)*cap_length;
axial_res = cap_length/capillary_segments; % "axial resolution" 
radial_res = (r_tissue- r_capillary(1))/tissue_layers; % 10 tissue layers
% radial_res = step-size outward between capillary and tissue
r_pos = r_capillary(1) : radial_res : r_tissue; % 10 concentric circles from radius of capillary to radius of tissue
c_seg_vol = pi * r_capillary(1)^2 * axial_res; % radius of a capillary segment volume


% g_cap is mass transfer (g_cap_total) along one "volume" slice of tissue from axial_res
g_cap = K_t_tot_dt(1)*2*pi*r_capillary(1)*axial_res; %4.4e-6*2*pi*r_capillary*axial_res;%original
R_up_capil(1:capillary_segments) = 1/(g_cap);
% R_up_capil(1:capillary_segments) =1e6 * 1/(g_cap);
% R_up_capil units of: nlO2e-1 * s* mmHg)

%Computation of segment center (radial)
for j = 1: tissue_layers
  for i = 1+capillary_segments*(j-1): j*capillary_segments % from cap segments 1 (j=1):500 (j=10, i = 50)
   r_center(i)= (r_pos(j)+r_pos(j+1))/2;
  end    
end
%  center is the difference between two adjacent tissue cylinders (treating
%  capillary as point in the middle (r_pos(1) and r_pos(2))

% r_center = from 1:50 = center of a tissue cylinder at each of the 50 capillary segments along the FIRST capillary
% r_center = from 51:100 = center of 2nd tissue cylinder at each of the 50 capillary segments along the Second capillary

% computation of segment volume
for j = 1: tissue_layers
  for i = 1+capillary_segments*(j-1): j*capillary_segments
   t_seg_vol(i) = pi * (r_pos(j+1)^2-r_pos(j)^2)*axial_res; %CV: in cm^3
  end    
end

% Computation of segment capacitance
for j = 1: tissue_layers
%  parfor (i = 1+capillary_segments*(j-1): j*capillary_segments,M)
  for i = 1+capillary_segments*(j-1): j*capillary_segments
   Cijt_tissue_capacitance(i) = PO2_t_solubility * t_seg_vol(i); % tissue capacitance
  end    
end


% -------------------------------------------
% --------- Oxygen Consumption parameters ------------
% ------------------------------------------

% Maximum consumption rate for the COMPLETE CAPILLARY 
M_total=1*8e-10;    
% M_total=5*8e-10;    

% michaelis menten coefficient (mmHg)
% --- original ---
% Km=0.5; 
% --- original ---

% From:
% Oxygen dependence of respiration in rat spinotrapezius muscle in situ Aleksander 
% S. Golub and Roland N. Pittman, 2012

Km= 0.8*randn(1,1) + 10.8;
% Km_min=10.0 ; 
% Km_max=11.6 ;
% Km = ( (Km_max-Km_min)*rand + Km_min ) ; 
% ------ comment out to randomize ----------
if StochasticRun==0
    Km=11.1;
end
% ------ comment out to randomize ----------


% % Maximum consumption rate for TISSUE SEGMENT (M_0 - (mlO2 *ml^-1*sec^-1))
M_0=M_total/(cap_length*pi*(r_tissue^2-r_capillary(1)^2));
% % --------------------
% 
% % Matrix of Max O2 Consumption for a single tissue segment
M_elem = M_0 .* t_seg_vol;

% -------------------------------------------
% --------- Oxygen Consumption parameters ------------
% ------------------------------------------

% CV: Initialize pressure in the capillary as "cap_press" along position
cap_press(1:capillary_segments,1:N)=0;
% for downstream multiplication, we need "multip" variable to be 1xt_elem (not 1:cap_segm) as defined in cap_press
multip(1:t_elem)=0;
% Used to save pressure in the capillary @ position 1 (arterial end of capillary)

% End_segmentcenter_module = toc ;


% ----------------------------------------
% ----------------------------------------
% ------ Admittance_matrix.m module ------
% ----------------------------------------
% ----------------------------------------


Y_Cdt(1:pulm_t_elem,1:pulm_t_elem,1:N)=0;
Y(1:t_elem,1:t_elem)=0;
g_L_R(1:t_elem)=0;
g_d_u(1:t_elem)=0;
[Y, Y_Cdt, g_L_R, g_d_u] = AdmittanceMatrixInitialization_d1( ...
    Y, Y_Cdt, ...
    r_capillary, axial_res, ...
    t_elem, capillary_segments, tissue_layers,...
    R_up_capil, Cijt_tissue_capacitance, ...
    tissue_volume, radial_res, r_pos, c_seg_vol, ...
    PO2_t_D, PO2_t_solubility, secperbeat, N);



% End_admittancematrix_module = toc ;

% ----------------------------------------
% ----------------------------------------
% ---- End of init_tissue.m module -------
% ----------------------------------------
% ----------------------------------------


% -------------------------------------------------------------------
% --------- Calculate O2 Module for Initialization Parameters ------------
% ------------------------------------------------------------------

% Calculate the Oxygen Consumption 
part_one = (Km + tissue_pO2(1:t_elem,1)) ;
part_two = tissue_pO2(1:t_elem,1)./ part_one ;
part_three = 1*M_elem(1:t_elem)' .* part_two ; % With M0
compare = max(part_three, 0) ;
PO2_consmp(1:t_elem,1) = compare;

% Calculate the flow of new blood into the next capillary segment
O2_conc_CapFlow_perUnitVol = Qb(1)*secperbeat*(1/1000)/c_seg_vol; % concentration in a ?branch?
Fraction_CapO2Conc_withNewVol = 1/(1+O2_conc_CapFlow_perUnitVol); 
c_conct_v=O2_conc_CapFlow_perUnitVol*Fraction_CapO2Conc_withNewVol;

% HCT deleted, SEE DERIVATION on NOTES FROM 20231215_slides
Cap_O2_conct_pres =  (2/r_capillary(1))*secperbeat*(1/1000)*K_t_tot_dt(1); 

Cap_O2_conc(1,1) = alpha_c * Arterial_PO2(1) + Hct(1)*(MCHC(1)/100)*O2_Hb * Adair_table(round(Arterial_PO2(1))) ;
% Cap_O2_conc(1,1) = alpha_c * PO2(1,1) + Hct(1)*(MCHC(1)/100)*O2_Hb * Adair_table(round(PO2(1,1))) ;

% --------------------------------------------------------
% -------- 9/6/26: Change Initialization of cap_press ------

% for x=1:capillary_segments
%         % --- using PO2 ------
%         SaO2(x,1) = (Cap_O2_conc(x,1) - alpha_c * Arterial_PO2(1)) / (Hct(1)*(MCHC(1)/100) * O2_Hb) ; %hemoglobin oxygen saturation curve
%         % --- using PO2 ------
%         SaO2_clamped = min(max(SaO2(x,1), 0), S_max_fit_150);
%         cap_press(x,1) = fzero(@(pO2) SaO2_pred(pO2) - SaO2_clamped, [0,S_max_fit_150]);
% end

Hb_cap=Hct(1)*(MCHC(1)/100)*O2_Hb;
O2_content_tbl=alpha_c*pO2_grid_content+Hb_cap*SaO2_pred_grid;
Cap_O2_conc_clamped=min(max(Cap_O2_conc(1:capillary_segments,1),O2_content_tbl(1)),O2_content_tbl(end));
cap_press(1:capillary_segments,1)=interp1(O2_content_tbl,pO2_grid_content,Cap_O2_conc_clamped,'linear');
SaO2(1:capillary_segments,1)=SaO2_pred(cap_press(1:capillary_segments,1));
% --------------------------------------------------------
% -------- Change Initialization of cap_press ------



Cap_O2_conct_gradient(1:capillary_segments,1:N) = 0 ;
Cap_O2_conct_gradient(1,1) = 0 ;
Cap_O2_conct_gradient(2:capillary_segments,1) = cap_press(2:capillary_segments,1) - tissue_pO2(2:capillary_segments,1) ;

Flow_Towards_AxialUnit(1:capillary_segments,1:N) = 0;
Flow_Towards_AxialUnit(2:(capillary_segments-1),1) = Cap_O2_conc(1:(capillary_segments-2), 1);
Flow_Towards_AxialUnit(capillary_segments,1) = Cap_O2_conc(capillary_segments-1, 1);

Flow_Away_AxialUnit(1:capillary_segments,1:N) = 0;
Flow_Away_AxialUnit(1:capillary_segments,1) = Cap_O2_conc(1:capillary_segments, 1);

Net_flow_AxialUnit(1:capillary_segments,1:N) = 0 ;

Cap_O2_conc(2:capillary_segments, 1) = Cap_O2_conc(2:capillary_segments,1) ...
    + 2*O2_conc_CapFlow_perUnitVol * (Flow_Towards_AxialUnit(2:capillary_segments,1) - Flow_Away_AxialUnit(2:capillary_segments,1) ) ...
    - Cap_O2_conct_pres * Cap_O2_conct_gradient(2:capillary_segments,1);

sum_array = sum(Cap_O2_conc(1:capillary_segments,1)) ;
Cap_O2_conc_avg(1)=Hct(1)*sum_array/capillary_segments;


PO2_cycleAvg_plot(1:duration)=0; 
PO2_cycleAvg_plot(1:equilibrationA)=sum(tissue_pO2(1:t_elem,1))/t_elem;
PO2_cycle_minimum(1:duration)=0;
PO2_cycle_minimum(1:equilibrationA)=min(tissue_pO2(1:t_elem,1));
PO2_consumption_cycle(1:duration)=0;
PO2_consumption_cycle(1:equilibrationA)=sum(PO2_consmp(1:t_elem,1))/t_elem;
CapPress_Avg_cycle(1:duration)=0;
CapPress_Avg_cycle(1:equilibrationA)=sum(cap_press(1:capillary_segments,1)) / capillary_segments;
SaO2_avg_Cycle(1:duration)=0;
SaO2_avg_Cycle(1:equilibrationA)=sum(SaO2(1:capillary_segments,1))/capillary_segments;

pulm_CapPress_Avg_cycle(1:duration)=0;
pulm_CapPress_Avg_cycle(1:equilibrationA)=sum(pulm_cap_press(1:pulm_capillary_segments,1)) / pulm_capillary_segments;
PO2_shell_avg_perVol(1:duration,1:tissue_layers)=0;
pulm_SaO2_avg_Cycle(1:duration)=0;
pulm_SaO2_avg_Cycle(1:equilibrationA)=sum(pulm_SaO2(1:pulm_capillary_segments,1))/pulm_capillary_segments;
% ----------------------------------------
% ----------------------------------------
% -- Continued Cardivasc_file_withsave.m --
% ----------------------------------------
% ----------------------------------------

% fac_rep = "factor to repeat"? 
% used in for loop as kk=1:fac_rep to calculate volumes
fac_rep = 2;
Ra_const = (pi^2 .* seg_R0 .* (seg_Len).^3);
La_const =(pi .* (seg_Len).^2 .* seg_L0);

% ----------------------------------------
% ----------------------------------------
% --- Allocate matrix for variables used in script
% ----------------------------------------
% ----------------------------------------

% --- CV: 8/17/23 ---
R_heart(1:4,1:N) = 0;
R_heart_avg(1:4,1:duration)=0;
% --- CV: 8/17/23 ---

% C_avg(1:N)=0.22; % CV commented out 4-19-23 -> Unclear why this needs a value of 0.22
% C_avg(1:N)=0;
Cap_O2_conc_avg(1:N)=0;
PO2_cell_sum(1:N)=0;

% Casey changed variables from 1:monit_cycles to 1:duration --------
V_I_avg(1:duration)=0;
Vpl_avg(1:duration)=0;
SV(1:duration)=0;
Ox_deliv(1:duration)=0;
CO(1:duration)=0; % cardiac output
CardiacIndex(1:duration)=0; % cardiac index
FluidOverload(1:duration)=0; % fluid overload adjusted for body weight
Avg_CardiacIndex(1:duration)=0;
percent_SBP_Start(1:duration)=0;
SystemicVascularResistance(1:duration)=0;
BloodVolumeLossIteration_avg(1:duration)=0;

NFR_avg(1:duration)=0;
Average_fluid_flux_perCapLength_JvC_avg(1:duration)=0;

Qbnch_bl_avg(1:duration)=0;
Qb_tm_avg(1:duration)=0; 
Qb_pulm_avg(1:duration)=0;

PO2_consumption_body(1:duration)=0;

Ox_deliv_bleed(1:duration)=0;
J_bleed_avg(1:duration)=0;
J_res_avg(1:duration)=0;
J_lymph_at_capillary(1:N)=0;
J_lymph_at_capillary_avg(1:duration)=0;
Relative_LypmhFlow_avg(1:duration)=0;
EDV(1:duration)=0;
Pbnch_tot_avg(1:duration)=0;
% Tissue average time parameters

CapO2conc_avg_plot(1:duration)=0;
PO2_avg(1:N)=0;
PO2_minimum_avg(1:N)=0 ;
PO2_consumption_avg(1:N)=0;
cap_press_VenousEnd(1:N)=0;
PO2_tm_cell_avg(1:duration, 1: t_elem)=0;
PO2_tm_space_avg(1:duration)=0;
PO2_tm_capdir_avg(1:duration,1:tissue_layers)=0;
PO2_capdir_avg(1:N,1:tissue_layers)=0;

pulm_PO2_dt_avg(1:N)=0;
pulm_PO2_minimum_dt(1:N)=0 ;
pulm_PO2_consumption_dt_avg(1:N)=0;
pulm_cap_press_ArterialEnd(1:N)=0;
pulm_PO2_cell_sum(1:N)=0;
pulm_PO2_capdir_avg(1:N,1:pulm_tissue_layers)=0;

J_res_avg_plot(1:duration)=0;
MAP(1:duration)=0; % MAP
SBP(1:duration)=0; % Systolic BP
DBP(1:duration)=0; % Diastolic BP
shockindex(1:duration)=0 ;

Hb_gain_dt_avg(1:duration)=0;

Plasma_Dextrose_Osmoles_Metabolized_avg(1:duration)=0;
Plasma_Dextrose_Osmoles_Metabolized_sum(1:duration)=0;
Osmoles_change_avg(1:duration)=0;
Weight_prot_bld_avg(1:duration)=0;
Cpl_avg(1:duration)=0;
C_I_avg(1:duration)=0;
Pprot_pl_avg(1:duration)=0;
Pprot_I_avg(1:duration)=0;
Plasma_dilution_percent_dt_avg(1:duration)=0;
Fibrinogen_gain_dt_avg(1:duration)=0;
Fibrinogen_pool_avg(1:duration)=0;

% -----------------------------------------------------------
% ----- Uncheck if you want to monitor for variables --------
% ----- for the full time (i.e 0:1:duration*N)---------------
% -----------------------------------------------------------

% OvertimeVariables = Module_InitializeOvertimeVars(N, duration, N_branch, N_seg, N_pulm, ...
%     Left_Ventricle, Right_Ventricle, Left_Atrium, Right_Atrium, ...
%     Cpl_body, C_I_body, Pprot_pl, Pprot_I, Plasma_compartment, Plasma_loss_rate, ...
%     Hb_level, Hb_gain, Hb_loss, Hb_pool, ...
%     Vpl, V_I, Plasma_dilution_percent_dt, ...
%     Hct, TBW, TBW_Osmoles, Osmolarity, ...
%     RBCF, RBCF_loss, RBCF_Osmoles, RBCF_Osmolarity, ...
%     NRBCF, NRBCF_Osmoles, NRBCF_Osmolarity, ...
%     Plasma_Osmoles, Plasma_Osmolarity, Osmoles_difference, Osmoles_change, ...
%     ECF, ECF_Osmoles, ECF_Osmolarity, ISF_P, ISF_Osmoles, ISF_Osmolarity, ...
%     Plasma_Dextrose_Osmoles, Plasma_Dextrose_Osmoles_Metabolized, Total_blood_loss, Calculated_blood_volume, ...
%     Fibrinogen_level, Fibrinogen_gain_dt, Fibrinogen_loss, Fibrinogen_pool, Fibrinogen_dilution_volume, ...
%     Adjusted_platelet_count, Platelets_gain, Platelets_loss, Platelets_pool, Uncorrected_platelets_count, ...
%     PT_dilution_curve_dt, INR, Colloid_compartment, ...
%     CapillaryDiameter_um, viscfacrel45, Cvar, viscfactrel, relative_apparent_viscosity, ...
%     NFR, J_lymph, ...
%     Pseg, R_brnch_art, R_pulm, R_systemic_vein, ...
%     RBC_transfusion_rate, Plasma_transfusion_rate, Platelet_transfusion_rate);



% Pseg1_avg(1:duration)=0 ; 
% Pseg1_avg(1) = Pseg(1,1) ;
% Ra_avg(1:duration)=0;
% La_avg(1:duration)=0;

RBCF_loss_CONSUMPTION_dt(1:N)=0;
Fibrinogen_loss_CONSUMPTION_dt(1:N)=0;
Plasma_loss_CONSUMPTION_dt(1:N)=0;
Platelet_loss_CONSUMPTION_dt(1:N)=0;
BloodVolumeLossIteration_dt(1:N)=0;
RBCF_loss_CONSUMPTION_avg(1:duration)=0;
Fibrinogen_Consumption_avg(1:duration)=0;
Plasma_loss_CONSUMPTION_avg(1:duration)=0;
Platelet_loss_CONSUMPTION_avg(1:duration)=0;




% -----------------------------------------------------------
% ----- Uncheck if you want to monitor for variables --------
% ----- for the full time (i.e 0:1:duration*N)---------------
% -----------------------------------------------------------

CapPressStart(1:duration)=0 ;
Cap_O2_conct_gradient(1:capillary_segments,1:N)=0;

Plasma_transfusion_rate_dt(1:N)=0 ;
Hb_gain_dt(1:N)=0 ;
Plasma_Dextrose_Osmoles_Metabolized_dt(1:N)=0 ;
Hct_dt(1:N)=0 ;
Hct_dt(1) = Hct(1) ;

Platelet_transfusion_rate_dt(1:N)=0 ;
Prehospital_AS_rate_infused_dt(1:N)=0 ;  
Prehospital_CPD_rate_infused_dt(1:N)=0 ; 
ER_CPD_rate_infused_dt(1:N)=0 ; 
OR_CPD_rate_infused_dt(1:N)=0 ; 
ER_AS_rate_infused_dt(1:N)=0 ; 
OR_AS_rate_infused_dt(1:N)=0 ; 

Prehospital_AS_rate_infused_sum(1:duration)= 0;  
Prehospital_CPD_rate_infused_sum(1:duration)=0; 
ER_CPD_rate_infused_sum(1:duration)=0;
OR_CPD_rate_infused_sum(1:duration)=0;
ER_AS_rate_infused_sum(1:duration)=0; 
OR_AS_rate_infused_sum(1:duration)=0; 

TBW_avg(1:duration)=0;
TBW_Osmoles_avg(1:duration)=0;
Osmolarity_avg(1:duration)=0;
Adjusted_platelet_count_avg(1:duration)=0;
Total_blood_loss_avg(1:duration)=0;

Plasma_transfusion_rate_avg(1:duration)=0;
CPD_infusion_rate_mlsec(1:duration)=0;
AS_infusion_rate_mlsec(1:duration)=0;
Total_inert_fluid_transfused_mlsec(1:duration)=0;
Total_inert_fluid_transfused_sum(1:duration)=0;
Total_Crystalloid_Infused(1:duration)=0;
Total_RBC_Infused(1:duration)=0;
Total_Plas_Infused(1:duration)=0;
Total_Plt_Infused(1:duration)=0;


length_last_heartcycle(1:duration)=0;

RBCF_loss_avg(1:duration)=0;
RBCF_avg(1:duration)=0;
RBCF_Osmoles_avg(1:duration)=0;
Hb_loss_avg(1:duration)=0;
Hb_pool_avg(1:duration)=0;
Plasma_loss_rate_avg(1:duration)=0;
Colloid_loss_rate_avg(1:duration)=0;
Colloid_compartment_avg(1:duration)=0;
Plasma_compartment_avg(1:duration)=0;
Plasma_Dextrose_Osmoles_avg(1:duration)=0;
Osmoles_difference_avg(1:duration)=0;
Plasma_Osmoles_avg(1:duration)=0;
Plasma_Osmolarity_avg(1:duration)=0;
ISF_Osmoles_avg(1:duration)=0;
ISF_avg(1:duration)=0;
ISF_Osmolarity_avg(1:duration)=0;
RBCF_Osmolarity_avg(1:duration)=0;
NRBCF_Osmoles_avg(1:duration)=0;
NRBCF_avg(1:duration)=0;
NRBCF_Osmolarity_avg(1:duration)=0;
ECF_avg(1:duration)=0;
ECF_Osmoles_avg(1:duration)=0;
ECF_Osmolarity_avg(1:duration)=0;
Calculated_blood_volume_avg(1:duration)=0;
percentbloodloss(1:duration)=0;
Hb_level_avg(1:duration)=0;
Plasma_dilution_percent_avg(1:duration)=0;
PT_dilution_curve_avg(1:duration)=0;
INR_avg(1:duration)=0;
Fibrinogen_gain_avg(1:duration)=0;
Fibrinogen_loss_avg(1:duration)=0;
Fibrinogen_dilution_volume_avg(1:duration)=0;
Fibrinogen_level_avg(1:duration)=0;
Platelets_gain_avg(1:duration)=0;
Platelets_loss_avg(1:duration)=0;
Platelets_pool_avg(1:duration)=0;
Uncorrected_platelets_count_avg(1:duration)=0;

% Hgb rolling sum initialization
Hgb_cumsum_window = 10 * sectomin;
Rolling_sum_Hgb = 0;
Rolling_avg_Hgb(1:duration) = 0;
Hgb_crit = 3.0;

% Casey added "sum" variables to track total volumes per second for variables -----------------------------

NFR_sum(1:duration)=0;
J_bleed_sum(1:duration)=0;
J_res_sum(1:duration)=0;
J_lymph_sum(1:duration)=0;
J_lymph_avg(1:duration)=0;

Total_blood_loss_sum(1:duration)=0;
Total_vol_transfused_sum(1:duration)=0;

Volume2Transfer_3rdspace=0;
ThirdSpacing_Vol(1:N)=0;
ThirdSpacing_Vol_sum(1:duration)=0;
HydrostaticPressScaling(1:duration)=0;

RBCF_loss_sum(1:duration)=0;
Hb_loss_sum(1:duration)=0;
Plasma_loss_rate_sum(1:duration)=0;
Colloid_loss_rate_sum(1:duration)=0;
Colloid_compartment_sum(1:duration)=0;
Plasma_Dextrose_Osmoles_sum(1:duration)=0;
Osmoles_difference_sum(1:duration)=0;
Fibrinogen_gain_sum(1:duration)=0;
Fibrinogen_loss_sum(1:duration)=0;
Platelets_gain_sum(1:duration)=0;
Platelets_loss_sum(1:duration)=0;
Platelets_pool_sum(1:duration)=0;

VlV_avg(1:duration)=0 ;
PlV_avg(1:duration)=0 ;
QlV_avg(1:duration)=0 ;
VrV_avg(1:duration)=0 ;
PrV_avg(1:duration)=0 ;
QrV_avg(1:duration)=0 ;
VlA_avg(1:duration)=0 ;
PlA_avg(1:duration)=0 ;
QlA_avg(1:duration)=0 ;
VrA_avg(1:duration)=0 ;
PrA_avg(1:duration)=0 ;
QrA_avg(1:duration)=0 ;
Ra_avg(1:duration)=0 ;
La_avg(1:duration)=0 ;
Pseg1_avg(1:duration)=0 ;

ISF_Osmoles_avg(1:duration)=0 ;
NRBCF_Osmolarity_avg(1:duration)=0 ;

R_branch_artery_starting=R_brnch_art(1,:);
R_branch_vein_starting=R_brnch_vein(1,:);
R_pulm_starting=R_pulm(1,:);

% Variables used to Save PVQ of specific heart cycles (fig 1B) ------
PVQ_time_index=0;
O2_mod_time_index=0;

tissue_Cylinder_O2(1:t_elem,6)=0;
tissue_capillary_O2(1:capillary_segments,6)=0;
tissue_o2_consumption(1:t_elem,6)=0;
alveolar_cylinder_O2(1:pulm_t_elem,6)=0;
alveolar_capillary_O2(1:pulm_capillary_segments,6)=0;
alveolar_o2_consumption(1:t_elem,6)=0;

tissue_o2_consumption(1:pulm_t_elem,6)=0;
tissue_O2_extraction(1:duration)=0;
tissue_O2_extraction_keytimepoints(1:duration)=0;

tissue_lactate(1:duration)=2.2;
current_lactate(1:duration)=0;
lactate_generation(1:duration)=0;
lactate_metabolism(1:duration)=0;
lactate_met_gen(1:duration)=0;
Oxygen_debt(1:duration)=0;
O2_deficit(1:duration)=0;
lactate_made = 0;

VO2_O2consmp(1:duration)=0;

% ------------------------------------------------------
% Initialize pressure Volume graphing variables ----------
% ------------------------------------------------------
% Variables specifically for plotting the Pressure-Volume curves at different time points
LV_PVQ(1:3,N*60*6)=0;
Aorta_PVQ(1:3,N*60*6)=0;
% Time points to save for the PV curves
BeforeBleed=(phaseOne-60):phaseOne;
BeforeEMS=(phaseTwo-60):phaseTwo;
BeforeED=(phaseThree-60):phaseThree;
BeforeOR=(phaseFour-60):phaseFour;
BeforeHemostasis=(surgical_hemostasis-30):(surgical_hemostasis+30);
AtRecovery=phaseFive:(phaseFive+60);

% end of Casey added variables for plotting ---------------------------

start_params = [PtAge, ptsex, weight, height, BodySurfaceArea, BMI, ... % index 1-6
    Stochastic_Hct, Stochastic_Fibrinogen_level, Stochastic_INR, Stochastic_Adjusted_platelet_count, ...% index 7-10
    TIC_onoff, FibrinoConsump_factor, PlasConsump_factor, PltConsump_factor, RBCF_Consump_factor, ... % index 11-15
    J_bleed_initial, HR_resting, Stochastic_HR, ATLS_class, ... % index     16-20
    ... % LVEDVol, LAVol, RAVol, RVEDD, RVE_Area, RV_vol, ... % index 21-26
    Left_Ventricle(1,1), Left_Atrium(1,1), Right_Atrium(1,1), RVEDD, RVE_Area, Right_Ventricle(1,1), ... % index 21-26
    Stochastic_HiddenBleed, Stoch_Endothel_onoff, Emax(1), lactate_clearance ... % index 27
    ] ; 

Time_params =[...
    phaseOne, phaseTwo, phaseThree, ...
    phaseFour_min, phaseFourB_min, surgical_hemostasis_min, ...
    phaseFive_min, phaseSix_min];

% End_plotvariableinitialize_module = toc ;

% -----------------------------------------
% -----------------------------------------
% Initialize time module
% -----------------------------------------
% -----------------------------------------

start_one_cycle(1:duration)=0;
end_GDTpulse_module(1:duration)=0;
end_heartchamber1(1:duration)=0;
end_heartchamber2(1:duration)=0;
end_heartchamber3(1:duration)=0;
end_heartchamber4(1:duration)=0;
end_volume_module(1:duration)=0;
end_pressure_module(1:duration)=0;
end_flow_module(1:duration)=0;
end_bleeding_module(1:duration)=0;
end_resucitation_module(1:duration)=0;
end_fluidbalance_module(1:duration)=0;
start_O2_consumption_module(1:duration)=0;
end_consumption_module2(1:duration)=0;
end_t2N_loop(1:duration)=0;
end_Record_Overtime_module(1:duration)=0;
end_avgAnd_HR_module_pt1(1:duration)=0;
end_avgAnd_HR_module_pt3_avg(1:duration)=0;
end_avgAnd_HR_module_pt4_HR(1:duration)=0;
end_avgAnd_HR_module_pt5_RbleedSecbeat(1:duration)=0;
end_avgAnd_HR_module(1:duration)=0;
end_colconc_oncpress_module(1:duration)=0;
end_viscosity_module(1:duration)=0;
end_tracksum_module(1:duration)=0;
end_cyclicvariable_module(1:duration)=0;
end_1cycle(1:duration)=0;

% -----------------------------------------
% ------------------------------------
% --------- Start of Simulation -------
% -----------------------------------------
% -----------------------------------------

for cycle = 1 : duration

% If a patient is volume overloaded the interpolation
% will fail with an imaginary number. As a work around
% we can include try/catch to break the loop if an exception occurs
% uncomment for:
% try % start of try/catch

% start_one_cycle(cycle) = toc ;

if mod(cycle,10) == 1
    cycle
end

% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------
%% Start of PAMPer module to update give_plasma Prehospital
% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------

if PAMPerModule == 1 % only Run PAMPer module if set to "yes"
    if cycle >= phaseTwo && cycle <= phaseThree  % only assess PAMPer module in Prehospital phase after EMS arrives

        % --------------------------------------------------
        % First guarantee that control arm receives 1L crystalloid fluid 
        % --------------------------------------------------
        if ControlVsPlasma == 0 && Total_Crystalloid_Infused(cycle-1) <= 1000 && active_Crystalloid_infusion == 0
            % crystalloid_mlmin = 1000/Crystalloid_flowspeed;
            crystalloid_mlmin = crystalloid_bag_volume / Prehosp_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
            end_crystalloid_infusion = cycle+ceil(1000/crystalloid_mlmin)*sectomin;
            give_crystalloid(cycle:end_crystalloid_infusion) = 1;
            active_Crystalloid_infusion = 1;
        end

% NOTE TO SELF - NIGHT OF 2/16 ---- I seem to be giving too mch crystalloid
% - i think i need a way to turn off the active crystalloid infusion
% variable ---> or actually it might be fine based on pamper module



        % --------------------------------------------------
        % 2nd: Run Pamper Module to assess if RBC transfusion or Plasma
        % Transfusion should occur
        % --------------------------------------------------
        % Run the Module 1x a minute
        if mod(cycle,sectomin) == 0    
               Minute = cycle/sectomin ;

               prod =  PAMPer_d3(...
                    equilibrationC, ...
                    phaseOne, phaseTwo, phaseThree, phaseFour, ...
                    phaseFourB, phaseFive, phaseSix, Minute, ...
                    SBP, HR, tissue_lactate, shockindex, ...
                    PtAge, ...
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
                    cycle, duration, ...
                    sectomin) ;     


        % --------------------------------------------------
        % 3rd: Use updated give crystalloid function to see if crystalloid
        % is given
        % --------------------------------------------------
        if give_crystalloid(cycle)
            % crystalloid_mlmin = 50;
            crystalloid_mlmin = crystalloid_bag_volume / Prehosp_flowspeed; % convert this to ml/min for crystalloid (450ml / x min) = x ml/min
        else
            crystalloid_mlmin = 0;
        end

        pulse_blood_expanded = prod.pulse_blood_expanded;
        
        rbcprodnum = prod.rbc;
        plasprodnum = prod.plas;

        % if pulse_blood_expanded(cycle,1) == 1 && rbcprodnum(4,cycle) == 0
        %     "pause"
        % end
        
        tmp_rbc = prod.rbc_num;
        tmp_plasma = prod.plas_num;
        
        give_rbc = prod.give_rbc;
        give_plasma = prod.give_plasma;
        
        give_crystalloid = prod.give_crystalloid;

        % save includsion/exclusion criteria qualification:
        RBC_inclusion = prod.RBC_inclusion ;
        PAMPer_Criteria = prod.PAMPer_Criteria ;

        active_Crystalloid_infusion = prod.active_Crystalloid_infusion;
        active_RBC_transfusion = prod.active_RBC_transfusion;
        active_Plasma_transfusion = prod.active_Plasma_transfusion;
        end_crystalloid_infusion = prod.end_crystalloid_infusion;
        end_RBC_infusion = prod.end_RBC_infusion;
        end_plasma_infusion = prod.end_plasma_infusion;



        end % end of mod(cycle,sectomin)


    end % end of if cycle > phaseTwo and <= phaseThree
end % end of if PAMPermodule == 1

% end_PAMPer_module(cycle) = toc ;



% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------
%% Start of GDT definition module to update give_RBC , give_platelet, give_wb
% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------
% possibly move this down to where calculations are occuring. For now not
% priority

% if GDTmodule == 1  % only Run GDT module if set to "yes"
if GDTmodule == 1 || PAMPerModule == 1  % only Run GDT module for GDT module = yes or if doing PAMPer comparison
  % if cycle >= phaseFourB && cycle < duration-1  % only assess GDT module after labs have come back
  if cycle >= phaseFourB  % only assess GDT module after labs have come back
    prod = GDT_module_d3( ...
        equilibrationC, phaseOne, phaseTwo, phaseThree, phaseFour, ...
        phaseFourB, phaseFive, phaseSix, ...
        ED_flowspeed, OR_flowspeed, Recovery_flowspeed, TimeToChangeBag, OR_TimeToChangeBag, ...
        SBP_minGDT, Hb_min_GDT, Hb_moderate_GDT, ...
        INR_low_GDT, INR_high_GDT, Adjusted_platelet_low_GDT, t_labs, ...
        SBP, Hb_level_avg, INR_avg, Adjusted_platelet_count_avg, ...
        GDT_WB_CCT_postED, ...
        pulse_blood_expanded, ...
        RBCmatrix, Plasmamatrix, Plateletmatrix, WBmatrix, ...
        tmp_rbc, tmp_plasma, tmp_plt, tmp_wb, ...
        rbcprodnum, plasprodnum, pltprodnum, wbprodnum, ...
        give_rbc, give_plasma, give_platelet, give_wb, ...
        duration, sectomin, cycle ...
    );

    pulse_blood_expanded = prod.pulse_blood_expanded;

    rbcprodnum = prod.rbc;
    plasprodnum = prod.plas;
    pltprodnum = prod.plt;
    wbprodnum = prod.wb;

    tmp_rbc = prod.rbc_num;
    tmp_plasma = prod.plas_num;
    tmp_plt = prod.plt_num;
    tmp_wb = prod.wb_num;

    give_rbc = prod.give_rbc;
    give_plasma = prod.give_plasma;
    give_platelet = prod.give_platelet ;
    give_wb = prod.give_wb ;

   end % End of GDT module -> if cycle > PhaseFourB
end % End of GDT module


% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------
% Start: update resuscitation after surgical hemostasis --------------------------
% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------


% CV:1/15/24 -> Discussed with Jansen about how after surg hemostasis
% (bleeding rate falls) but with "uncontrolled" resuscitation, SBP 
% increases and eventually redistribution of plasma compartment and Vpl causes the simulation to crash

% To fix this:
% 1. We are adding this code such that after surgical hemostasis when the
% surgeon "knows" hemostasis was achieved, if SBP is above 120, they would
% stop transfusing.
% Should it be 120 or a % of the starting SBP???
% 2. We are adjusting the plasma_compartment/Vpl such that if
% plasma_compartment > Vpl -> Plasma_compartment = Vpl


if strcmp(resusstrategy(1),"ResusPAMPer") == 1 || strcmp(resusstrategy(1),"ResusGDT") ~= 1
    % "We are doing goal directed therapy; You do not need to stop transfusion"
else
  % --- To turn off stop WB ------
  if cycle >= surgical_hemostasis && cycle < duration-1 && (AverageSBP_binned>SBP(equilibrationC-1) && BP_ender == 0)
  % --- To turn off stop WB ------

    "SBP has recovered, finish current blood product and stop additional transfusion"
    BP_ender=1;

    % for loop to find the time points at which a blood product is given. ex:
    % rb1 = 1 cycle before product given
    % rb2 = cycle at which product given
    % when condition is met, product counter increases by 1 (use product number+1)
    for future_cyc=cycle:duration
        rb1 = pulse_blood_expanded(future_cyc-1,1) ;
        rb2 = pulse_blood_expanded(future_cyc,1) ;
        plas1 = pulse_blood_expanded(future_cyc-1,2) ;
        plas2 = pulse_blood_expanded(future_cyc,2) ;
        plt1 = pulse_blood_expanded(future_cyc-1,3) ;
        plt2 = pulse_blood_expanded(future_cyc,3) ;
        wb1 = pulse_blood_expanded(future_cyc-1,4) ;
        wb2 = pulse_blood_expanded(future_cyc,4) ; 
        if (rb1 == 0 && rb2 == 1)
            rbcprodnum(:,future_cyc:duration) = 0 ;
        end
        if (plas1 == 0 && plas2 == 1)
            plasprodnum(:,future_cyc:duration) = 0 ;
        end
        if (plt1 == 0 && plt2 == 1)
            pltprodnum(:,future_cyc:duration) = 0 ;
        end
        if (wb1 == 0 && wb2 == 1)
            wbprodnum(:,future_cyc:duration) = 0 ;
        end

    end % end of: for following_cycles=cycle:duration

  end % end of:  if cycle >= phaseFour && cycle < duration-1 && (SBP(cycle-1)>SBP(equilibrationB-1) && BP_ender == 0)
end



% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------
% End: update resuscitation after surgical hemostasis --------------------------
% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------

% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------
% Resus (cycle) Module --------------------------
% -----------------------------------------------------------------------------------------------------
% -----------------------------------------------------------------------------------------------------


% # Calculate Crystalloid Infusion rates (ml/sec)
% # Calculate Transfusion Rates (ml/sec) for RBC, Plasma, Platelets
% # FINAL VARIABLE: J_res -> flow of resuscitation fluids

if ((cycle >= phaseTwo || cycle <= phaseSix)) % cycle < 10min (pre EMS) or > 240min (pt recovered)
% ----------------------------
% Prehospital_crystalloid_rate
% ----------------------------
% Only set a defined 1 L time of crystalloid if not doing PAMPer module
    if strcmp(resusstrategy(1),"ResusPAMPer") ~= 1
        if (cycle > phaseTwo && cycle <= phaseThree && crystalloid_prehosp == 1)
            give_crystalloid(cycle) = 1;
        end
    end

    if(cycle <= phaseTwo ) % In R script (<10min, pre EMS phase)
        Prehospital_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    elseif(cycle > phaseTwo && cycle <= phaseThree && crystalloid_prehosp == 0) % In R script (i>10 & i<=30)      
        Prehospital_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    elseif(cycle > phaseTwo && cycle <= phaseThree && crystalloid_prehosp == 1) % In R script (i>10 & i<=30)      
        % uncheck below if crystalloid is given in the field 
        Prehospital_crystalloid_rate(cycle) = crystalloid_mlmin * (1/sectomin);
    else 
        Prehospital_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    end

% ----------------------------
% ER_crystalloid_rate
% ----------------------------
    if(cycle > phaseThree && cycle <= phaseFour) % In R script (i>30 & i<=60)
        ER_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    else 
        ER_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    end
% ----------------------------
% OR_crystalloid_rate
% ----------------------------
    if(cycle > phaseFour && cycle <= phaseFive ) % In R script (i>60 & i<=160)
        OR_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    elseif(cycle > phaseFive && cycle <= phaseSix ) % In R script (i>160 & i<=240)
        OR_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    else
        OR_crystalloid_rate(cycle) = 0 * (1/sectomin) ;
    end


% ------------------------------------------------------------
% ---------- RBC replacement formulas ----------------
% ---------- Organization is for each phase add pulse table for rbc + wb ----------------
% ------------------------------------------------------------

% from WB module in R script 
% rbcprodunum(cycle,2) -> select rbc_volume
if (cycle > phaseTwo && cycle <= phaseThree) % In R script (i>10 & i<=30)
   RBC_transfusion_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(2,cycle)/Prehosp_flowspeed);
   RBC_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(2,cycle)/Prehosp_flowspeed) ; %wbprodunum -> select wb_rbc
elseif (cycle > phaseThree && cycle <= phaseFour) % In R script i>30 & i<=60
   RBC_transfusion_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(2,cycle)/ED_flowspeed)  ;
   RBC_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(2,cycle)/ED_flowspeed) ;
elseif (cycle > phaseFour && cycle <= phaseFive) % In R script i>60 & i<=81
   RBC_transfusion_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(2,cycle)/OR_flowspeed) ;
   RBC_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(2,cycle)/OR_flowspeed) ;
elseif (cycle > phaseFive && cycle <= phaseSix) % In R script i>160 & i<=240
   RBC_transfusion_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(2,cycle)/Recovery_flowspeed) ; 
   RBC_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(2,cycle)/Recovery_flowspeed) ; 
else
   RBC_transfusion_CCT = 0 ;
   RBC_transfusion_WB = 0 ;
end  
 
% Unit of ml/sec
RBC_transfusion_rate(cycle) = (1/sectomin) * (RBC_transfusion_CCT + RBC_transfusion_WB) ;

% ------------------------------------------------------------
% ---------- Plasma Replacement and transfusion formulas ----------
% ---------- Organization is for each phase add pulse table for plasma products + wb ----------------
% ------------------------------------------------------------

% Flow rates below are in ml/min 
if (cycle > phaseTwo && cycle <= phaseThree) % In R script (i>10 & i<=30)
    Plasma_FlowRate_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(4,cycle)/Prehosp_flowspeed) ; % Product volume / Time -> ml/min
    FlowRate_frmPlasma_inPlasma_unit    = pulse_blood_expanded(cycle,2) * plasprodnum(2,cycle)/Prehosp_flowspeed ;
    FlowRate_frmPlasma_inRBC_unit       = pulse_blood_expanded(cycle,1) * rbcprodnum(4,cycle)/Prehosp_flowspeed ;
    FlowRate_frmPlasma_inPLT_unit       = pulse_blood_expanded(cycle,3) * 5 * pltprodnum(2,cycle)/Prehosp_flowspeed ;    
    Plasma_FlowRate_CCT = FlowRate_frmPlasma_inPlasma_unit + FlowRate_frmPlasma_inRBC_unit + FlowRate_frmPlasma_inPLT_unit ;

elseif (cycle > phaseThree && cycle <= phaseFour) % In R script (i>30 & i<=60) 
    Plasma_FlowRate_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(4,cycle)/ED_flowspeed) ;
    FlowRate_frmPlasma_inPlasma_unit    = pulse_blood_expanded(cycle,2)*plasprodnum(2,cycle)/ED_flowspeed ;
    FlowRate_frmPlasma_inRBC_unit       = pulse_blood_expanded(cycle,1)*rbcprodnum(4,cycle)/ED_flowspeed ;
    FlowRate_frmPlasma_inPLT_unit       = pulse_blood_expanded(cycle,3)*5*pltprodnum(2,cycle)/ED_flowspeed ;
    Plasma_FlowRate_CCT = FlowRate_frmPlasma_inPlasma_unit + FlowRate_frmPlasma_inRBC_unit + FlowRate_frmPlasma_inPLT_unit ;        

elseif (cycle > phaseFour && cycle <= phaseFive) % In R script (i>60 & i<=81)
    Plasma_FlowRate_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(4,cycle)/OR_flowspeed) ;
    FlowRate_frmPlasma_inPlasma_unit    = pulse_blood_expanded(cycle,2)*plasprodnum(2,cycle)/OR_flowspeed ;
    FlowRate_frmPlasma_inRBC_unit       = pulse_blood_expanded(cycle,1)*rbcprodnum(4,cycle)/OR_flowspeed ;
    FlowRate_frmPlasma_inPLT_unit       = pulse_blood_expanded(cycle,3)*5*pltprodnum(2,cycle)/OR_flowspeed ;
    
    Plasma_FlowRate_CCT = FlowRate_frmPlasma_inPlasma_unit + FlowRate_frmPlasma_inRBC_unit + FlowRate_frmPlasma_inPLT_unit ;       
elseif (cycle > phaseFive && cycle <= phaseSix) % In R script (i>160 & i<=240)
    Plasma_FlowRate_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(4,cycle)/Recovery_flowspeed) ;
    FlowRate_frmPlasma_inPlasma_unit    = pulse_blood_expanded(cycle,2)*plasprodnum(2,cycle)/Recovery_flowspeed ;
    FlowRate_frmPlasma_inRBC_unit       = pulse_blood_expanded(cycle,1)*rbcprodnum(4,cycle)/Recovery_flowspeed ;
    FlowRate_frmPlasma_inPLT_unit       = pulse_blood_expanded(cycle,3)*5*pltprodnum(2,cycle)/Recovery_flowspeed ;
    Plasma_FlowRate_CCT = FlowRate_frmPlasma_inPlasma_unit + FlowRate_frmPlasma_inRBC_unit + FlowRate_frmPlasma_inPLT_unit ;

else
    Plasma_FlowRate_WB = 0 ;
    Plasma_FlowRate_CCT = 0;
end

% Vol (ml) from CCT and WB products transfused in 1 sec (convert from min)
% Unit of ml*(sec^-1)
Plasma_transfusion_rate(cycle) = (1/sectomin) * (Plasma_FlowRate_CCT + Plasma_FlowRate_WB) ;



% ----------------------------------------------------------------
% ------------ Platelet (Platlet Count, i.e. ~50e9/L, NOT Plt VOLUME)_transfusion_rate ------------------------
% ----------------------------------------------------------------
if( cycle > phaseTwo && cycle <= phaseThree) % in R script: if(i>10 & i<=30)
    Platelet_transfusion_CCT = (pulse_blood_expanded(cycle,3)*5*pltprodnum(3,cycle)*10^11/Prehosp_flowspeed) ;
    Platelet_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(7,cycle)*10^11/Prehosp_flowspeed) ;
elseif(cycle > phaseThree && cycle <= phaseFour) % in R script: else if(i>30 & i<=60)
    Platelet_transfusion_CCT = (pulse_blood_expanded(cycle,3)*5*pltprodnum(3,cycle)*10^11/ED_flowspeed) ; 
    Platelet_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(7,cycle)*10^11/ED_flowspeed) ; 
elseif(cycle > phaseFour && cycle <= phaseFourB) % in R script:  else if(i>60 & i<=81)
    Platelet_transfusion_CCT = (pulse_blood_expanded(cycle,3)*5*pltprodnum(3,cycle)*10^11/OR_flowspeed) ;
    Platelet_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(7,cycle)*10^11/OR_flowspeed) ;
elseif(cycle > phaseFourB && cycle <= phaseFive) % In R script i>81 & i<=160
    Platelet_transfusion_CCT = (pulse_blood_expanded(cycle,3)*5*pltprodnum(3,cycle)*10^11/OR_flowspeed) ; 
    Platelet_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(7,cycle)*10^11/OR_flowspeed) ; 
elseif(cycle > phaseFive && cycle <= phaseSix)% in R script: else if(i>160 & i<=240)
    Platelet_transfusion_CCT = (pulse_blood_expanded(cycle,3)*5*pltprodnum(3,cycle)*10^11/Recovery_flowspeed) ;
    Platelet_transfusion_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(7,cycle)*10^11/Recovery_flowspeed) ;
else
    Platelet_transfusion_CCT = 0 ;
    Platelet_transfusion_WB = 0 ;
end

% Unit of ml*(sec^-1)
Platelet_transfusion_rate(cycle) = (1/sectomin) * (Platelet_transfusion_CCT + Platelet_transfusion_WB) ;

% --------------------------------
% Prehospital_CPD_rate_infused % double checked
% --------------------------------
if (cycle >= phaseOne && cycle <= phaseThree ) % R script -> i<30
  Prehospital_CCT_CPD = pulse_blood_expanded(cycle,1)*rbcprodnum(5,cycle)/Prehosp_flowspeed + pulse_blood_expanded(cycle,2)*plasprodnum(7,cycle)/Prehosp_flowspeed + pulse_blood_expanded(cycle,3)*pltprodnum(4,cycle)/Prehosp_flowspeed ;
  Prehospital_WB_CPD =  pulse_blood_expanded(cycle,1)*wbprodnum(5,cycle)/Prehosp_flowspeed ;
else
  % Prehospital_CPD_rate_infused = 0 ;
  Prehospital_CCT_CPD = 0 ;
  Prehospital_WB_CPD = 0 ;
end
% Unit of ml*(sec^-1)
Prehospital_CPD_rate_infused(cycle) = (1/sectomin) * (Prehospital_CCT_CPD + Prehospital_WB_CPD) ;


% --------------------------------
% Prehospital_AS_rate_infused % double checked
% --------------------------------
% I think ~=0 was added because otherwise the pulseblood can be = 1 even
% when no products are actually given? I think i made it so that response/stopping therapy stops the prodnum table???? 

% if (cycle >= phaseOne && cycle <= phaseThree) % R script -> i<30
if (cycle >= phaseOne && cycle <= phaseThree && rbcprodnum(1,cycle) ~= 0 ) % R script -> i<30
  Prehospital_AS_rate_infused(cycle) = pulse_blood_expanded(cycle,1)*110/Prehosp_flowspeed ;
else 
  Prehospital_AS_rate_infused(cycle) = 0 ;
end

% --------------------------------
% ER_CPD_rate_infused % double checked
% --------------------------------
if (cycle > phaseThree && cycle <= phaseFour) % R script if(i>30 & i<=60)
  ER_CCT_CPD = pulse_blood_expanded(cycle,1)*rbcprodnum(5,cycle)/ED_flowspeed + pulse_blood_expanded(cycle,2)*plasprodnum(7,cycle)/ED_flowspeed + pulse_blood_expanded(cycle,3)*5*pltprodnum(4,cycle)/ED_flowspeed ;
  ER_WB_CPD = pulse_blood_expanded(cycle,4)*wbprodnum(5,cycle)/ED_flowspeed ;
else 
  % ER_CPD_rate_infused(cycle) = 0 ;
  ER_CCT_CPD=0;
  ER_WB_CPD=0;
end
% Unit of ml*(sec^-1)
ER_CPD_rate_infused(cycle) = (1/sectomin) * (ER_CCT_CPD + ER_WB_CPD) ;

% --------------------------------
%  ---- OR_CPD_rate_infused ------
% --------------------------------
% OR_CPD_rate_infused = 
% if(i>60 & i<=81) (pulse_blood_expanded$give_wb[i]*pick_wb(i, seed_wb, pulse_blood_expanded$give_wb[(i-1)], pulse_blood_expanded$give_wb[i])[6]/6) 
% else if(i>81 & i<=160) (pulse_blood_expanded$give_rbc[i]*pick_rbc(i, seed_rbc, pulse_blood_expanded$give_rbc[(i-1)], pulse_blood_expanded$give_rbc[i])[6]/6 + pulse_blood_expanded$give_plasma[i]*pick_plasma(i, seed_plasma, pulse_blood_expanded$give_plasma[(i-1)], pulse_blood_expanded$give_plasma[i])[6]/6 + pulse_blood_expanded$give_platelet[i]*5*pick_plt(i, seed_plt, pulse_blood_expanded$give_platelet[(i-1)], pulse_blood_expanded$give_platelet[i])[5]/6) 
% else if(i>160 & i<=240) (pulse_blood_expanded$give_rbc[i]*pick_rbc(i, seed_rbc, pulse_blood_expanded$give_rbc[(i-1)], pulse_blood_expanded$give_rbc[i])[6]/12 + pulse_blood_expanded$give_plasma[i]*pick_plasma(i, seed_plasma, pulse_blood_expanded$give_plasma[(i-1)], pulse_blood_expanded$give_plasma[i])[6]/12 + pulse_blood_expanded$give_platelet[i]*5*pick_plt(i, seed_plt, pulse_blood_expanded$give_platelet[(i-1)], pulse_blood_expanded$give_platelet[i])[5]/12) 
% else 0

if (cycle > phaseFour && cycle <= phaseFive) % R script i>60 & i <=160
    OR_CCT_CPD = pulse_blood_expanded(cycle,1)*rbcprodnum(5,cycle)/OR_flowspeed + pulse_blood_expanded(cycle,2)*plasprodnum(7,cycle)/OR_flowspeed + pulse_blood_expanded(cycle,3)*5*pltprodnum(4,cycle)/OR_flowspeed ;
    OR_WB_CPD = (pulse_blood_expanded(cycle,4)*wbprodnum(5,cycle)/OR_flowspeed) ;
elseif (cycle > phaseFive && cycle <= phaseSix) % R script (i>160 & i<=240)
    OR_CCT_CPD = (pulse_blood_expanded(cycle,1)*rbcprodnum(5,cycle)/Recovery_flowspeed + pulse_blood_expanded(cycle,2)*plasprodnum(7,cycle)/Recovery_flowspeed + pulse_blood_expanded(cycle,3)*5*pltprodnum(4,cycle)/Recovery_flowspeed) ;
    OR_WB_CPD = (pulse_blood_expanded(cycle,4)*wbprodnum(5,cycle)/Recovery_flowspeed) ;
else
    OR_CCT_CPD = 0 ;
    OR_WB_CPD = 0 ;
end
% Unit of ml*(sec^-1)
OR_CPD_rate_infused(cycle) = (1/sectomin) * (OR_CCT_CPD + OR_WB_CPD) ;

% --------------------------------
% ER_AS_rate_infused 
% --------------------------------
% if (cycle > phaseThree && cycle <= phaseFour) % in R script (i>30 & i<=60)
if (cycle > phaseThree && cycle <= phaseFour && rbcprodnum(1,cycle) ~= 0 ) % in R script (i>30 & i<=60)
    ER_AS_rate_infused(cycle) = (pulse_blood_expanded(cycle,1)*110/ED_flowspeed) ;
else
    ER_AS_rate_infused(cycle) = 0 ;
end
% Unit of ml*(sec^-1)*(iteration^-1)

% --------------------------------
% OR_AS_rate_infused
% --------------------------------
    if (cycle > phaseFour && cycle <= phaseFive && rbcprodnum(1,cycle) ~= 0 ) % in R script (i>60 & i<=160)
      % OR_AS_rate_infused = (pulse_blood_expanded(cycle,1)*110/6) ;
      % RBC contains 110ml of AS (additive solution). Original script^^
      % Added in rbcprodnum(1,cycle)/rbcprodnum(1,cycle))
      OR_AS_rate_infused(cycle) = (pulse_blood_expanded(cycle,1)*110/OR_flowspeed) ;
    % elseif (cycle > phaseFive && cycle <= phaseSix  ) % in R script (i>=160 & i<=240)
    elseif (cycle > phaseFive && cycle <= phaseSix && rbcprodnum(1,cycle) ~= 0 ) % in R script (i>=160 & i<=240)
      OR_AS_rate_infused(cycle) = (pulse_blood_expanded(cycle,1)*110/Recovery_flowspeed) ;
    else
      OR_AS_rate_infused(cycle) = 0 ;
    end


% ------------------------------------------------------------
end % end of Resus_cycle Module
% ------------------------------------------------------------


for t = 2:N
    
%--------------------------------------------------------
%--------------------------------------------------------
%% Start the heart.m module
%--------------------------------------------------------
%--------------------------------------------------------

% Calculate flow, volume, and pressure of each chamber of the heart
% With a Four chambers heart model with dynamic Aorta resistance and inductance
 
Rr(1)= Ra(t-1,1); % Rr -> dynamic Resistance calculation of aortic root
Lr(1)= La(t-1,1); % Lr -> dynamic Inductance calculation of pulm artery root


% Heart ID definitions:
% 1 = Left Ventricle
% 2 = Right Ventricle
% 3 = Left atrium 
% 4 = Right Atrium

% ---------------------
% 3 = Left atrium 
% ---------------------
    
heartid = 3; % created "heartid" variable to specify the chamber of the heart

Q_in = Qpulm(3,t-1) ;
P_out= Left_Ventricle(2,t-1);

% -------------------------------------
% -------------------------------------
% --- Casey and Jansen modified the way elastance, normalized time (tn) are
% --- calculated (2/25/25)
% -------------------------------------
% -------------------------------------

% I added a heart specific variable to keep track of time (t_heart) to keep track of where tN is along the linear curve that Tn generates
% When Enor switches from >0 back to ==0 I reset the “time” variable t_heart (reseting tn curve) and I reset tN at N variable (resetting the offset for each heart cycle)


% ---- original ------
% delay out of ventricle (delay(j))=0
% tn(t,heartid)=max((t-delay(heartid))/tmax(cycle), 0); 
% ---- original ------

    t_heart=t_heart+1;
    tn_absolute_value = (t_heart-delay(heartid))/tmax(cycle) ;
        % tn(t,heartid) = tn_at_N(heartid) + max(tn_absolute_value,0);
    tn(t,heartid) = max(tn_absolute_value,0);

    % En: is "normalized elastance" (Barnea Sheffer 1992)
    % In Barnea Sheffer 1992 -> En Left Ventricle coefficients: [0.1580 2.6850 -1.8410]
    % ------ Jamal's Original Code ---------
    % Enor=max(((En(3)*tn+En(2))*tn+En(1))*tn,0);
    % ------ Jamal's Original Code ---------
        
    % CV: Corrected Equation according to Barnea Sheffer 1992
    Enor=max((En_Atrium(3)*tn(t,heartid)^3)+(En_Atrium(2)*tn(t,heartid)^2)+(En_Atrium(1)*tn(t,heartid)),0);
    
    % CV: can delete, for troubleshooting and tracking variables -------
    Enor_cycle(t,heartid) = Enor ;
    % -----------------------------------------------------------------

% -------------------------------------
% -------------------------------------
% --- Casey and Jansen modified the way elastance, normalized time (tn) are
% --- calculated (2/25/25)
% -------------------------------------
% -------------------------------------

    % ---------------------------------------------------------------   
    % Left Atrium Volume --------------------------------------------
    % ---------------------------------------------------------------   
    Left_Atrium(1,t)=Left_Atrium(1,t-1)+(Q_in-Left_Atrium(3,t-1))* dt;
    Left_Atrium(1,t) = max(Left_Atrium(1,t),V0_HeartChamber(heartid));

    % ---------------------------------------------------------------   
    % Left Atrium Pressure --------------------------------------------
    % ---------------------------------------------------------------   
    % * looks like this is eq. 1 in Jamal 2014:
    % * Psyst,x(t) = max(Emax,x * E_N,c(tn)*(V_x(t)-V_x,0)0)

    % ------ Jamal's Original Code ---------   
    % P0=p.Emax*Emax(heartid)*Enor*(h.V-V0(heartid));
    % ------ Jamal's Original Code ---------

    % CV: 2/4/25 -> P0 renamed to P_systole
    P_systole(t,heartid)=max( Emax(heartid)*Enor*(Left_Atrium(1,t)-V0_HeartChamber(heartid)), 0);

    % * Emax = systolic function of LV (ejection max) [LV<-2, RV<-1, LA<-1, RA<-0]
    
    % * Left diastolic function (1 and 3); Right diastolic function (2 and 4)
    % D -> [7, 0.15, 0.025; 7, 0.06, 0.025; 7, 0.15, 0.09; 7, 0.15, 0.08 ]

    % Pdia(t,heartid)= (D(heartid,1)*log(D(heartid,3)*Left_Atrium(1,t))+D(heartid,2)*exp(D(heartid,3)*Left_Atrium(1,t)));
    Pdia(t,heartid)=D_thesis(heartid,1) * 10^(D_thesis(heartid,2)) * exp(D_thesis(heartid,2)*Left_Atrium(1,t)) + D_thesis(heartid,3)*log(D_thesis(heartid,4)*Left_Atrium(1,t)) ;
    
    P_chamber(t,heartid)=max(P_systole(t,heartid), Pdia(t,heartid)); 

    % eq. 2.6 in thesis -> "R" is the chambers valve resistance (𝑅𝑘𝑣)
    R_heart(heartid,t)=Kv(heartid)*P_chamber(t,heartid)+R_valve(heartid)+Rr(heartid);
    % For left atrium -> Kv(3) = 0; Rr(3) = 0 -> so:
    % R_heart(heartid,t)=R_valve(heartid);

    R_heart_tracker(heartid,t_heart)=R_heart(heartid,t);

    % ---------------------------------------------------------------   
    % Left Atrium Flow -> Left_Atrium(3,t) --------------------------
    % --------------------------------------------------------------- 
    Left_Atrium(3,t)=(P_chamber(t,heartid)-P_out)/R_heart(heartid,t);
    Left_Atrium(3,t)=max(Left_Atrium(3,t),0);

    Left_Atrium(2,t)=P_chamber(t,heartid)*(1-Left_Atrium(3,t)*(Kv(heartid)));

    % ---------------------------------------------------------------   
    % Track Left Atrium V,P,Q for the heart cycle --------------------------
    % --------------------------------------------------------------- 
    Left_Atrium_tracker(1:3,t_heart)=Left_Atrium(1:3,t);

% ---------------------
% end of First Heart Chamber
% ---------------------

% end_heartchamber1(cycle) = toc ;

% ---------------------
% 1 = Left Ventricle
% ---------------------

    heartid = 1;
 
    Q_in = Left_Atrium(3,t-1) ;
    P_out = Pseg(1,t-1) ; % pressure defined as "next step" in the circuit

    % ------ Original Code ---------
    % tn(t,heartid)=max( (t-delay(heartid))/tmax(cycle), 0);
    % ------ Original Code ---------

    tn_absolute_value = (t_heart-delay(heartid))/tmax(cycle) ;
    tn(t,heartid) = max(tn_absolute_value,0);


    % ------ Jamal's Original Code ---------
    % Enor=max(((En(3)*tn+En(2))*tn+En(1))*tn,0);
    % ------ Jamal's Original Code ---------
    % En = normalized Elastance -> From Barnea And Sheffer 1992 -> Appendix 
    % En Left Ventricle coefficients: [0.1580 2.6850 -1.8410]    
    % --- CV: Corrected equation according to Barnea and Scheffer 1992 -----
     Enor=max( (En_LeftVentricle(3)*tn(t,heartid)^3)+(En_LeftVentricle(2)*tn(t,heartid)^2)+(En_LeftVentricle(1)*tn(t,heartid)),0);    
    % Enor=max((En(cycle,3)*tn^3)+(En(cycle,2)*tn^2)+(En(cycle,1)*tn),0);
    % --- CV: Corrected equation according to Barnea and Scheffer 1992 -----

   Enor_cycle(t,heartid) = Enor ;

    % ---------------------------------------------------------------   
    % Left Ventricle Volume -> Left_Atrium(1,t) --------------------------
    % --------------------------------------------------------------- 
    Left_Ventricle(1,t)=Left_Ventricle(1,t-1)+(Q_in-Left_Ventricle(3,t-1))* dt;
    Left_Ventricle(1,t)=max(Left_Ventricle(1,t),V0_HeartChamber(heartid)); 

    % ---------------------------------------------------------------   
    % Left Ventricle Pressure -> Left_Atrium(2,t) --------------------------
    % --------------------------------------------------------------- 
    
    % * Systole Pressure -----------------------------------
    % ------ Original code ----------------
    % P0=Emax(heartid)*Enor*(Left_Ventricle(1,t)-V0(heartid));
    % ------ Original code ----------------
    P_systole(t,heartid)=max( Emax(heartid)*Enor*(Left_Ventricle(1,t)-V0_HeartChamber(heartid)), 0 );
    
    % * Diastolic Pressure -----------------------------------
    % ------ Jamal's Original code for Pdia of Left Ventricle ----------------
    % Pdia= (0.25*(10^-7.5)*c.D(1,2)*exp(c.D(1,3)*6.1*h.V))+(7*log(0.025*h.V));
    % ------ Jamal's Original code for Pdia of Left Ventricle ----------------
    Pdia(t,heartid)= D_thesis(heartid,1)* 10^(-7.5) * exp(D_thesis(heartid,2)*Left_Ventricle(1,t)) + D_thesis(heartid,3)*log(D_thesis(heartid,4)*Left_Ventricle(1,t));
    
    % * Compare Systolic v. Diastolic Pressure For Final Chamber Pressure -------------------------
    P_chamber(t,heartid)=max(P_systole(t,heartid),Pdia(t,heartid));
   
    if Pdia(t,heartid)>P_systole(t,heartid)
          SystoleDiastole(t_heart) = 0 ;
    end

   
    R_heart(heartid,t)=Kv(heartid)*P_chamber(t,heartid)+R_valve(heartid)+Rr(heartid);
    R_heart_tracker(heartid,t_heart)=R_heart(heartid,t);

   % Lr	-> dynamic calculation of pulm artery root
   % h.Q = (Lr(heartid)/(Lr(heartid)+ R(heartid)* SecPerBeatPerCycle(cycle)))*h.Q + ((P0-Po)* SecPerBeatPerCycle(cycle))/(Lr(heartid)+R(heartid)* SecPerBeatPerCycle(cycle));
   % Here the 0 prevents "negative" flow ->
   % selects the "max" of either h.Q (flow out of LV) or 0
   % ex. C = max(A,B) returns an array with the largest elements taken from A or B.
   % h.Q=max(h.Q,0); 
%    h.Q=max(h.Q);
   % h.P=P0*(1-h.Q*(Kv(heartid)));

% --- original --- 
% h.Q = (c.Lr(j)/(c.Lr(j)+R*dt))*h.Q + ((P0-Po)*dt)/(c.Lr(j)+R(j)*dt);
% --- original ---

   % LRsecbeat = Lr(heartid)+R_heart(heartid,t)*SecPerBeatPerCycle(cycle) ;
   LRsecbeat = Lr(heartid)+R_heart(heartid,t)*dt ;
    
   % ---------------------------------------------------------------  
   % Left Ventricle Flow -> Left_Atrium(3,t) --------------------------
   % --------------------------------------------------------------- 
   Left_Ventricle(3,t)=(Lr(heartid)/(LRsecbeat))*Left_Ventricle(3,t-1) + ((P_chamber(t,heartid)-P_out)* dt)/(LRsecbeat);
   Left_Ventricle(3,t)=max(Left_Ventricle(3,t),0); 

   Left_Ventricle(2,t)=P_chamber(t,heartid)*(1-Left_Ventricle(3,t)*(Kv(heartid)));
   Left_Ventricle_tracker(1:3,t_heart)=Left_Ventricle(1:3,t);


% ---------------------
% end of Second Heart Chamber
% ---------------------

% end_heartchamber2(cycle) = toc ;

% ---------------------
% 4 = Right Atrium
% ---------------------

heartid = 4; 


% clear h Qi Po R
    Q_in = Qvein(t-1); %input flow (i.e. from previous segment?) % based off line 1226 h.V=
    P_out = Right_Ventricle(2,t-1) ;

    % ------ Original Code ---------
    % tn(t,heartid)=max( (t-delay(heartid))/tmax(cycle), 0);
    % ------ Original Code ---------
    tn_absolute_value = (t_heart-delay(heartid))/tmax(cycle) ;
    tn(t,heartid) = max(tn_absolute_value,0);

    % ------ Jamal's Original Code ---------
    % Enor=max(((En(3)*tn+En(2))*tn+En(1))*tn,0);
    % ------ Jamal's Original Code ---------

    % --- CV: Corrected equation according to Barnea and Scheffer 1992 -----
     % Enor=max((En(3)*tn^3)+(En(2)*tn^2)+(En(1)*tn),0);    
    % --- CV: Corrected equation according to Barnea and Scheffer 1992 -----
    Enor=max((En_Atrium(3)*tn(t,heartid)^3)+(En_Atrium(2)*tn(t,heartid)^2)+(En_Atrium(1)*tn(t,heartid)),0);    
    Enor_cycle(t,heartid) = Enor ;

    % Right_Atrium(1,t)=Right_Atrium(1,t-1)+(Q_in-Right_Atrium(3,t-1))* SecPerBeatPerCycle(cycle);
    Right_Atrium(1,t)=Right_Atrium(1,t-1)+(Q_in-Right_Atrium(3,t-1))* dt;

    Right_Atrium(1,t)=max(Right_Atrium(1,t),V0_HeartChamber(heartid)); 

    P_systole(t,heartid)=max(Emax(heartid)*Enor*(Right_Atrium(1,t)-V0_HeartChamber(heartid)),0);

    % Pdia(t,heartid)=(D(heartid,1)*log(D(heartid,3)*Right_Atrium(1,t))+D(heartid,2)*exp(D(heartid,3)*Right_Atrium(1,t)));
    Pdia(t,heartid)= D_thesis(heartid,1) * 10^(D_thesis(heartid,2)) * exp(D_thesis(heartid,2)*Right_Atrium(1,t)) + D_thesis(heartid,3)*log(D_thesis(heartid,4)*Right_Atrium(1,t));
 
    P_chamber(t,heartid)=max(P_systole(t,heartid),Pdia(t,heartid)); 
    % P_chamber(t,heartid)=P_systole(t,heartid);

    R_heart(heartid,t)=Kv(heartid)*P_chamber(t,heartid)+R_valve(heartid)+Rr(heartid);
    R_heart_tracker(heartid,t_heart)=R_heart(heartid,t);

    Right_Atrium(3,t)=max((P_chamber(t,heartid)-P_out)/R_heart(heartid,t),0);
    Right_Atrium(3,t)=max(Right_Atrium(3,t),0);
    Right_Atrium(2,t)=P_chamber(t,heartid)*(1-Right_Atrium(3,t)*(Kv(heartid)));

    Right_Atrium_tracker(1:3,t_heart)=Right_Atrium(1:3,t);

% ---------------------
% end of Third Heart Chamber
% ---------------------

% end_heartchamber3(cycle) = toc ;

% ---------------------
% 2 = Right Ventricle
% ---------------------
heartid = 2;

    Q_in = Right_Atrium(3,t-1) ;
    P_out = Ppulm(1,t-1) ;

    % ------ Original Code ---------
    % tn(t,heartid)=max( (t-delay(heartid))/tmax(cycle), 0 );
    % ------ Original Code ---------
    tn_absolute_value = (t_heart-delay(heartid))/tmax(cycle) ;
    tn(t,heartid) = max(tn_absolute_value,0);

    % ------ Jamal's Original Code ---------
    % Enor=max(((En(3)*tn+En(2))*tn+En(1))*tn,0);
    % ------ Jamal's Original Code ---------

    % En Right Ventricle coefficients: [-1.934, 6.568, -3.374]
    % EN_rightvent = [-1.934, 6.568, -3.374]
    % --- CV: Corrected equation according to Barnea and Scheffer 1992 -----
    % Enor=max((En(3)*tn^3)+(En(2)*tn^2)+(En(1)*tn),0);
    Enor=max((En_rightvent(3)*tn(t,heartid)^3)+(En_rightvent(2)*tn(t,heartid)^2)+(En_rightvent(1)*tn(t,heartid)),0);
    % --- CV: Corrected equation according to Barnea and Scheffer 1992 -----

    Enor_cycle(t,heartid) = Enor ;

    % Volume Calculation --------
    % Right_Ventricle(1,t) = Right_Ventricle(1,t-1) + (Q_in-Right_Ventricle(3,t-1))* SecPerBeatPerCycle(cycle) ;
    Right_Ventricle(1,t) = Right_Ventricle(1,t-1) + (Q_in-Right_Ventricle(3,t-1))* dt ;
    
    Right_Ventricle(1,t)=max(Right_Ventricle(1,t),V0_HeartChamber(heartid)); 


    % P0=Emax(heartid)*Enor*(Right_Ventricle(1,t)-V0(heartid));
    P_systole(t,heartid)=max(Emax(heartid)*Enor*(Right_Ventricle(1,t)-V0_HeartChamber(heartid)),0);

    % Pdia(t,heartid)=(D(heartid,1)*log(D(heartid,3)*Right_Ventricle(1,t))+D(heartid,2)*exp(D(heartid,3)*Right_Ventricle(1,t)));
    Pdia(t,heartid)= D_thesis(heartid,1) * 10^(D_thesis(heartid,2)) * exp(D_thesis(heartid,2)*Right_Ventricle(1,t)) + D_thesis(heartid,3)*log(D_thesis(heartid,4)*Right_Ventricle(1,t));
   
    P_chamber(t,heartid)=max(P_systole(t,heartid),Pdia(t,heartid));
    % P_chamber(t,heartid)=P_systole(t,heartid);
  
    R_heart(heartid,t)=Kv(heartid)*P_chamber(t,heartid)+R_valve(heartid)+Rr(heartid);
    R_heart_tracker(heartid,t_heart)=R_heart(heartid,t);
    
    % Flow Calculation --------
    Right_Ventricle(3,t) = max((P_chamber(t,heartid)-P_out)/R_heart(heartid,t),0);
    Right_Ventricle(3,t) = max(Right_Ventricle(3,t),0) ;
    
    % Pressure Calculation --------
    Right_Ventricle(2,t) = P_chamber(t,heartid)*(1-Right_Ventricle(3,t)*(Kv(heartid)));

    Right_Ventricle_tracker(1:3,t_heart)=Right_Ventricle(1:3,t);

% ---------------------
% end of Fourth Heart Chamber
% ---------------------
% end_heartchamber4(cycle) = toc ;


%--------------------------------------------------------
%--------------------------------------------------------
%-----END of heart Module --------------------------
%--------------------------------------------------------
%--------------------------------------------------------


% -----------------------------------------------------
% -----------------------------------------------------
%% Keeping Track of the Heart cycle
% -----------------------------------------------------
% -----------------------------------------------------

% CV 3/3/2025:
% This is a bit confusing, but there are now 3 "times" to keep track of.
% 1. First we have the overall cycle time (equal to seconds). So 1 cycle is 1 "second" of simulation time
% 2. Next we have "dt" time which is 1:N (or 1:500). This is for approximating differential equations
% 3. We now have "t_heart" time. This is recording where we are in the
% heart cycle. I.e. if we have a heart rate of 50 bpm -> in 1.2 seconds for
% 1 beat. So 1.2 sec is >our 500 iterations (dt) and would lead to the HR
% being out of sync. So now we have the heart variables being saved with respect to the heart beat time "t_heart" 

    if Enor_cycle(t-1,heartid) > 0 && Enor_cycle(t,heartid) == 0
        length_last_heartcycle(cycle) = t_heart;

        SBP(cycle)= max(Left_Ventricle_tracker(2,1:t_heart)); % Systolic Blood Pressure        
         
        CO_min(cycle)=min(Left_Ventricle_tracker(1,1:t_heart)); % for cycle 1: ~40ml
        CO_max(cycle)=max(Left_Ventricle_tracker(1,1:t_heart)); % for cycle 1: ~120ml
        
        DBP(cycle)= min(Left_Ventricle_tracker(2,1:t_heart)); % Diastolic Blood Pressure
        MAP(cycle)=DBP(cycle)+(1/3)*(SBP(cycle)-DBP(cycle));   

        VlV_avg(cycle) = sum(Left_Ventricle_tracker(1,1:t_heart)) / t_heart ;
        PlV_avg(cycle) = sum(Left_Ventricle_tracker(2,1:t_heart)) / t_heart ;
        QlV_avg(cycle) = sum(Left_Ventricle_tracker(3,1:t_heart)) / t_heart ;
    
        VrV_avg(cycle) = sum(Right_Ventricle_tracker(1,1:t_heart)) / t_heart ;
        PrV_avg(cycle) = sum(Right_Ventricle_tracker(2,1:t_heart)) / t_heart ;
        QrV_avg(cycle) = sum(Right_Ventricle_tracker(3,1:t_heart)) / t_heart ;
    
        VlA_avg(cycle) = sum(Left_Atrium_tracker(1,1:t_heart)) / t_heart ;
        PlA_avg(cycle) = sum(Left_Atrium_tracker(2,1:t_heart)) / t_heart ;
        QlA_avg(cycle) = sum(Left_Atrium_tracker(3,1:t_heart)) / t_heart ;
    
        VrA_avg(cycle) = sum(Right_Atrium_tracker(1,1:t_heart)) / t_heart ;
        PrA_avg(cycle) = sum(Right_Atrium_tracker(2,1:t_heart)) / t_heart ;
        QrA_avg(cycle) = sum(Right_Atrium_tracker(3,1:t_heart)) / t_heart ;  

        R_heart_avg(1:4,cycle)=sum((R_heart_tracker(1:4,1:t_heart)),2) / t_heart ;

        Vbnch_avg(1:N_branch,cycle) = sum((Vbnch_tracker(1:N_branch,1:t_heart)),2) / t_heart ;
        Pbnch_avg(1:N_branch,cycle) = sum((Pbnch_tracker(1:N_branch,1:t_heart)),2) / t_heart ;
        Qbnch_inp_avg(1:N_branch,cycle) = sum((Qbnch_inp_tracker(1:N_branch,1:t_heart)),2) / t_heart ;
        Qbnch_out_avg(1:N_branch,cycle) = sum((Qbnch_out_tracker(1:N_branch,1:t_heart)),2) / t_heart ;
        R_brnch_art_avg(cycle,1:N_branch) = sum(R_brnch_art_tracker(1:t_heart,1:N_branch)) / t_heart ;
        R_brnch_vein_avg(cycle,1:N_branch) = sum(R_brnch_vein_tracker(1:t_heart,1:1:N_branch)) / t_heart ;

        Ra_avg(cycle) = sum(Ra_tracker(1:t_heart)) / t_heart ;
        La_avg(cycle) = sum(La_tracker(1:t_heart)) / t_heart ;
        Vseg_avg(1:N_seg,cycle) = sum((Vseg_tracker(1:N_seg,1:t_heart)),2) / t_heart ;
        Pseg_avg(1:N_seg,cycle) = sum((Pseg_tracker(1:N_seg,1:t_heart)),2) / t_heart ;
        Qseg_avg(1:N_seg,cycle) = sum((Qseg_tracker(1:N_seg,1:t_heart)),2) / t_heart ;

        Vvein_avg(cycle) = sum(Vvein_tracker(1:t_heart)) / t_heart ;
        Pvein_avg(cycle) = sum(Pvein_tracker(1:t_heart)) / t_heart ;
        Qvein_avg(cycle) = sum(Qvein_tracker(1:t_heart)) / t_heart ;

        R_pulm_avg(cycle,1:N_pulm) = sum(R_pulm_tracker(1:t_heart,1:N_pulm)) ./ t_heart ;
        % Qpulm_inp_avg(1:N_pulm,cycle) = sum((Qpulm_inp_tracker(1:N_pulm,1:t_heart)),2) / t_heart ;
        Vpulm_avg(1:N_pulm,cycle) = sum((Vpulm_tracker(1:N_pulm,1:t_heart)),2) / t_heart ;
        Ppulm_avg(1:N_pulm,cycle) = sum((Ppulm_tracker(1:N_pulm,1:t_heart)),2) / t_heart ;
        Qpulm_avg(1:N_pulm,cycle) = sum((Qpulm_tracker(1:N_pulm,1:t_heart)),2) / t_heart ;

        % ----------------------------------------------
        % Reset Tracker Variables back to 0: -----------
        Left_Ventricle_tracker(:,1) = Left_Ventricle_tracker(:,t_heart); % assuming minimum heart rate is ~50 -> 60/50*N = 600
        Left_Ventricle_tracker(:,2:3000) = 0; % assuming minimum heart rate is ~50 -> 60/50*N = 600
        
        Pseg_tracker(:,1:3000)= 0; % Diastolic Blood Pressure
        R_heart_tracker(:,1:3000)= 0;
    
        Ra_tracker(1:3000,:)= 0;
        La_tracker(1:3000,:)= 0;
        Vseg_tracker(:,1:3000)= 0;
        Pseg_tracker(:,1:3000)= 0;
        Qseg_tracker(:,1:3000)= 0;

        Vvein_tracker(1:3000)= 0;
        Pvein_tracker(1:3000)= 0;
        Qvein_tracker(1:3000)= 0;        
    
        R_pulm_tracker(1:3000,1:N_pulm)=0;
        Qpulm_inp_tracker(1:N_pulm,1:3000)=0;
        Vpulm_tracker(1:N_pulm,1:3000)=0;
        Ppulm_tracker(1:N_pulm,1:3000)=0;
        Qpulm_tracker(1:N_pulm,1:3000)=0;
        
        Qpulm_venous_cycle_sum(1:t_heart)=0;

        SystoleDiastole(1:3000) = 1 ;

        heartsync = 1;

       t_heart=1; % reset t_heart back to 1
    end

% -----------------------------------------------------
% -----------------------------------------------------
% End of Keeping Track of the Heart cycle
% -----------------------------------------------------
% -----------------------------------------------------


% -----------------------------------------------------
% -----------------------------------------------------
%% Segment Volumes, Pressure, Flow
% -----------------------------------------------------
% -----------------------------------------------------

time_factor = dt/fac_rep;

Qseg_bnch(:,t-1) = 0;
Qseg_bnch(1,t-1) = Qbnch_inp(1,t-1);
Qseg_bnch(2,t-1) = Qbnch_inp(2,t-1)+Qbnch_inp(3,t-1);
Qseg_bnch(6,t-1) = Qbnch_inp(4,t-1);
Qseg_bnch(7,t-1) = Qbnch_inp(5,t-1);
Qseg_bnch(8,t-1) = Qbnch_inp(6,t-1);
Qseg_bnch(9,t-1) = Qbnch_inp(7,t-1);

Vseg(1,t) = Vseg(1,t-1) + (Left_Ventricle(3,t) - (Qseg(2,t-1)+Qbnch_inp(1,t-1))) * time_factor;

Vseg(2:N_seg-1,t) = Vseg(2:N_seg-1,t-1) + (Qseg(2:N_seg-1,t-1) - (Qseg(3:N_seg,t-1)+Qseg_bnch(2:N_seg-1,t-1))) * time_factor;

Vseg(N_seg,t) = Vseg(N_seg,t-1) + (Qseg(N_seg,t-1)-Qbnch_inp(7,t-1))*time_factor;

V = Vseg(:,t);
V2 = V.*V;
V3 = V2.*V;
Pseg(:,t) = a3_trans.*V3 + a2_trans.*V2 + a1_trans.*V + a0_trans;

mu_r = viscos_fac * exp(2.6 * Hct_dt(t-1));
Vrow = V';

Ra(t,:) = (Ra_const ./ (Vrow.*Vrow)) * mu_r;
La(t,:) = La_const ./ Vrow;

La_seg = La(t,2:N_seg)';
Ra_seg = Ra(t,2:N_seg)';

denom = La_seg + Ra_seg*time_factor;

Q_old_fac(2:N_seg,t) = La_seg ./ denom;
P_factor(2:N_seg,t) = denom;

dP = Pseg(1:N_seg-1,t) - Pseg(2:N_seg,t);

Qseg(1,t) = Left_Ventricle(3,t-1) - (Qseg(2,t-1)+Qbnch_inp(1,t-1));

Qseg(2:N_seg,t) = Q_old_fac(2:N_seg,t).*Qseg(2:N_seg,t-1) + (dP*time_factor)./P_factor(2:N_seg,t);


% for kk= 1:fac_rep
%     % flow through a segment branch = [ Branch flow input position 1, position
%     % 2+3, 0 0 0 position 4, position 5, position 6, position 7 ]
% 
%     Qseg_bnch(1:N_seg,t-1) = [Qbnch_inp(1,t-1) Qbnch_inp(2,t-1)+Qbnch_inp(3,t-1) 0 0 0 Qbnch_inp(4,t-1) Qbnch_inp(5,t-1) Qbnch_inp(6,t-1) Qbnch_inp(7,t-1)]';% auxiliary vector
% 
%     % Calc time_factor instead of repeat calculation of denominator (should be faster)
%     time_factor = dt/fac_rep;
% 
%     % Update segment volumes
%     Vseg(1, t) = Vseg(1, t-1) + (Left_Ventricle(3, t) - (Qseg(2, t-1) + Qbnch_inp(1, t-1))) * time_factor;
%     Vseg(2:N_seg-1, t) = Vseg(2:N_seg-1, t-1) + (Qseg(2:N_seg-1, t-1) - (Qseg(3:N_seg, t-1) + Qseg_bnch(2:N_seg-1, t-1))) * time_factor;
%     Vseg(N_seg, t) = Vseg(N_seg, t-1) + (Qseg(N_seg, t-1) - Qbnch_inp(7, t-1)) * time_factor;
% 
%     Pseg(:,t) = a3_trans.* (Vseg(:,t).^3) + a2_trans.*( Vseg(:,t).^2)+ a1_trans .* (Vseg(:,t))+a0_trans; %a3, a2, a1, a0 are pressure-volume cubic relation parameters from Excel 
% 
%     Vseg_tracker(:,t_heart)=Vseg(:,t);
%     Pseg_tracker(:,t_heart)=Pseg(:,t);
% 
%     % --- Jamal original ----
%     % Pseg(:,t) = c.a3'.* (Vseg(:,t).^3) + c.a2'.*( Vseg(:,t).^2)+ c.a1' .* (Vseg(:,t))+c.a0';
%     % --- Jamal original ----
% 
%     % Barnea & Scheafer 1992 
%     % ---- Relative Viscosity -----
%     mu_r = viscos_fac*exp(2.6*Hct_dt(t-1)) ; % mu_r = relative viscosity = 1.0 for Hct = 0.44
%     Ra(t,:)= ((pi^2 .* seg_R0 .* (seg_Len).^3)./(Vseg(:,t)'.^2)) * mu_r;
%     % ----- Relative Viscosity -------
% 
%     % Ra(t,:)= ((pi^2 .* seg_R0 .* (seg_Len).^3)./(Vseg(:,t)'.^2))*viscos_fac*exp(2.6*Hct_dt(t-1));
%     La(t,:) =(pi .* (seg_Len).^2 .* seg_L0)./(Vseg(:,t)');
%     % Casey added -> Ra and La look like they are only used in -> 
%     % 1. Flow equation below
%     % 2. ***But also Ra(1) and La(1) are used in heart calculations for updated
%     % Rr and Lr which are used heart modules for Resistance (Rr) and the 
%     % dynamic calculation of pulm artery root (Lr) 
%     % h.Q = (Lr(heartid)/(Lr(heartid)+ R(heartid)* SecPerBeatPerCycle(cycle)))*h.Q + ((P0-Po)* SecPerBeatPerCycle(cycle))/(Lr(heartid)+R(heartid)* SecPerBeatPerCycle(cycle));
% 
%     Ra_tracker(t_heart,:)=Ra(t,:);
%     La_tracker(t_heart,:)=La(t,:);
% 
%     % ------------------------------------
%     % ----  Flow equation parameters -----
%     % ------------------------------------
%     % --- ChatGPT optimized code ------
%     denom = La(t,2:N_seg)'+ Ra(t,2:N_seg)'.* time_factor;
%     Q_old_fac(2:N_seg, t) = La(t, 2:N_seg)' ./ denom;
%     P_factor(2:N_seg, t) = denom;
%     % Q_old_fac(2:N_seg,t) =La(t,2:N_seg)'./(La(t,2:N_seg)'+Ra(t,2:N_seg)'.* SecPerBeatPerCycle(cycle)/fac_rep);
%     % P_factor(2:N_seg,t) = (La(t,2:N_seg)'+Ra(t,2:N_seg)'.* SecPerBeatPerCycle(cycle)/fac_rep);
%     % --- ChatGPT optimized code ------
% 
%     % Compute Segment Flow
%     Qseg(1,t) = (Left_Ventricle(3,t-1) - (Qseg(2,t-1)+Qbnch_inp(1,t-1)));
%     % Qseg(2:N_seg,t) = Q_old_fac(2:N_seg,t).* Qseg(2:N_seg,t-1) + (( Pseg(1:N_seg-1,t)-Pseg(2:N_seg,t) ).* SecPerBeatPerCycle(cycle)/fac_rep)./P_factor(2:N_seg,t);
%     Qseg(2:N_seg,t) = Q_old_fac(2:N_seg,t).* Qseg(2:N_seg,t-1) + (( Pseg(1:N_seg-1,t)-Pseg(2:N_seg,t) ).* dt/fac_rep)./P_factor(2:N_seg,t);
%     % ------------------------------------
%     % ----  Flow equation parameters -----
%     % ------------------------------------
% 
% end

% volume of a branch = volume of branch at time t=t-1 + flow into branch at
% t=t-1 - flow out of branch at t=t-1
% Vbnch(:,t) = Vbnch(:,t-1)+ (Qbnch_inp(:,t-1)- Qbnch_out(:,t-1))* SecPerBeatPerCycle(cycle);
Vbnch(:,t) = Vbnch(:,t-1)+ (Qbnch_inp(:,t-1)- Qbnch_out(:,t-1))* dt;
Vbnch_tracker(:,t_heart)=Vbnch(:,t);

% Vbnch(:,t) = Vbnch(:,t-1)+ (Qbnch_inp(:,t-1)- Qbnch_out(:,t-1))* dt;

% Flow into pulmonary circuit = [ flow of Right Ventricle, Q pulm segment
% 1 (pulm artery), Q pulm segment 2 (lungs) ] 
% Qpulm_inp(:,t-1)= [ v.h(2,t-1).Q  Qpulm(1,t-1) Qpulm(2,t-1)]';%auxiliary vector
Qpulm_inp(:,t-1)= [ Right_Ventricle(3,t-1)  Qpulm(1,t-1) Qpulm(2,t-1)]';%auxiliary vector
Qpulm_inp_tracker(:,t_heart) = Qpulm_inp(:,t-1);

% volume of pulmonary segment = previous volume + input flow into pulm
% system - flow of pulmonary system -> does that mean previous volume + change in flow?
% Vpulm(:,t) = Vpulm(:,t-1)+(Qpulm_inp(:,t-1) - Qpulm(:,t-1))* SecPerBeatPerCycle(cycle);
Vpulm(:,t) = Vpulm(:,t-1)+(Qpulm_inp(:,t-1) - Qpulm(:,t-1))* dt;
Vpulm_tracker(:,t_heart)=Vpulm(:,t);
% Vpulm(:,t) = Vpulm(:,t-1)+(Qpulm_inp(:,t-1) - Qpulm(:,t-1))* dt;

% Do we want to subtract from Vvein here?
% original -> Vvein = Tot-Volume - (Volume of 4 heart chambers + Volume of
% aortic segments + volume of pulmonary segments + Volume of aortic
% branches)
% this seems to be the only place where the volume affects the cardiac
% cycle

% % % %%%%%% ********* -----------------------
% % % %%%%%% ********* -----------------------
% % % %%%%%% ********* -----------------------
% VERY IMPORTANT LINE
% AS FAR AS I CAN TELL Vvein is the only part that links Vtot/Calculated_blood_volume (which includes
% the plasma osmoles/infusion/bleeding) with the heart modules (which
% calculates pressure, volume, flow for each segment

% Casey changed Calculated_blood_volume(t) to Calculated_blood_volume(t-1)

% I think this is correct. The vein volume would be Total volume - volume
% of heart - volume of pulm sys - vol. of aortic segments - vol. aortic branches
% We aren't doing total body water, rather Vtot which is RBCF + PV = total
% "blood volume"

% original -------
% Vvein(t)=Vtot(t)-(v.h(1,t).V+v.h(2,t).V+v.h(3,t).V+v.h(4,t).V+ones(1,N_seg)*Vseg(:,t)+ones(1,N_pulm)*Vpulm(:,t)+ones(1,N_branch)*Vbnch(:,t));
% ----------------

Vvein(t)=Calculated_blood_volume(t-1)-(Left_Ventricle(1,t)+Right_Ventricle(1,t)+Left_Atrium(1,t)+Right_Atrium(1,t)+sum(Vseg(:,t))+sum(Vpulm(:,t))+sum(Vbnch(:,t)));
Vvein_tracker(t_heart)=Vvein(t);

% % % %%%%%% ********* -----------------------
% % % %%%%%% ********* -----------------------
% % % %%%%%% ********* -----------------------
% % % %%%%%% ********* -----------------------

% if BleedingLocation=0 % BleedingLocation=0 -> Venous
% Vvein(t)=Vtot(t-1) - J_bleed(t_1)*dt -(Left_Ventricle(1,t)+Right_Ventricle(1,t)+Left_Atrium(1,t)+Right_Atrium(1,t)+ones(1,N_seg)*Vseg(:,t)+ones(1,N_pulm)*Vpulm(:,t)+ones(1,N_branch)*Vbnch(:,t));
% end


% end_volume_module(cycle) = toc ;


%--------------------------------------------------------------------
%--------------------------------------------------------------------
%% Pressures
%--------------------------------------------------------------------
%--------------------------------------------------------------------

% https://link.springer.com/article/10.1007/s00134-022-06862-3
% argues c should be:
% c=0.96 * 0.038 * (94.17 + 0.193 * PtAge) / (4.5 * ((0.9)^(PtAge-15))) * 0.007184 * (height^0.725) * (weight^0.425) ;


% c=0.038 * (94.17 + 0.193 * PtAge) / (4.5 * ((0.9)^(PtAge-15))) * 0.007184 * (height^0.725) * (weight^0.425) ;
% Pmsa = (0.96*Pvein(t-1)) + (0.04 * MAP(cycle-1)) + (c*CO(cycle-1))
% https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7454998/
% It was previously suggested that the analogue mean systemic filling pressure (Pmsa) can be calculated according to the Eq 1 [12]:
% Pmsa=(0.96×CVP)+(0.04×MAP)+(c×CO)
% where CVP is central venous pressure, MAP is mean arterial pressure, CO is cardiac output and
% c is a factor to adjust the influence of resistance to venous return according to the patient’s age, height and weight [9]. Factor c in humans was defined as (Eq 2):
% c=0.038×(94.17+0.193×age)/(4.5×[0.9(age−15)]×0.007184×[height0.725]×[weight0.425])
% GCVC=ΔVs/ΔMSFP
% Δ MSFP is a change of mean systemic filling pressure measured before and after the change in stressed

% https://journals.physiology.org/doi/full/10.1152/japplphysiol.00897.2018
% The driving pressure for venous return (VRdp) was defined as MSFP-CVP.
% Venous return (VR) was defined as VRdp divided by resistance to venous return (RVR). RVR is the reciprocal of the slope of the VR curve, or RVR = (MSFP-CVP)/CO

% if cycle > phaseTwo
% %     if percentbloodloss(cycle-1) > 15
% %         deltaSVR = ( SystemicVascularResistance(cycle-1) / SystemicVascularResistance(phaseOne-1) ) ;
% %         V0sv(cycle) = V0sv(cycle-1)*deltaSVR ;
%         Esv=1e-1*0.0057 ; % CV made up increase -> for proof of concept, try double?
% %         Rba = (1/deltaSVR)*[15.57, 6.2, 4.14, 2.32, 3.00, 11.85, 2.91 ];
% %         Rbv = deltaSVR*[7.27, 2.91, 1.94,  1.12, 1.45, 5.82, 1.45 ]; 
% %          % V0sv_minimum = 1000;        
% %         if V0sv(cycle) < V0sv_minimum
% %             V0sv(cycle) = V0sv_minimum;
% %         end
% %     end
% end

% Esv = elastance of venous system=0.0057
% Pvein(t) = Esv' .*(Vvein(t) - V0sv');
Pvein(t) = Esv' .*(Vvein(t) - V0_vein(cycle));
% Pvein(t) = Esv(cycle)' .*(Vvein(t) - V0sv(cycle));
% Ep = elastance of branch = [1.75,0.7,0.467,0.27,0.35,1.4,0.35]
% Pbnch(:,t) = Eb'.* ( Vbnch(:,t) - V0b');
Pbnch(:,t) = Eb'.* ( Vbnch(:,t) - V0b');
Pbnch_tracker(:,t_heart) = Pbnch(:,t);
% Pbnch(:,t) = Eb(cycle,:)'.* ( Vbnch(:,t) - V0b');

% Pbnch_tot(t) = ((ones(1,N_branch)*Pbnch(:,t))/N_branch);
Pbnch_tot(t) = ( sum(Pbnch(:,t)) ) / N_branch ;

% Ep = elastance of pulmonary system = [0.2 0.18 0.08]
% EV0p = I thought maybe initial volume of pulmonary system? [40,70,122]
Ppulm(:,t) = E_pulm' .*(Vpulm(:,t)-V0_pulm');
Ppulm_tracker(:,t_heart) = Ppulm(:,t);

% end_pressure_module(cycle) = toc ;


%---------------------------------------------------------------------
%---------------------------------------------------------------------
%% Flows
% Calculate Flows of heart/aorta module
%---------------------------------------------------------------------
%---------------------------------------------------------------------
% Rsv=0.004;%orig 0.004; 
% SystemicVascularResistance(cycle) = ( ( MAP(cycle) - Pvein_avg(cycle) ) / ( CO(cycle)*sectomin / 1000 ) ) ; % in PRU units, mmHg⋅min⋅mL --> multiply by 80 to get cgs units
% CV attempt at editing?
% Rsv_minimum=0.002 ;

% if cycle > phaseTwo
%     if percentbloodloss(cycle-1) > 15
%         R_systemic_vein(cycle) = R_systemic_vein(cycle-1)* ( SystemicVascularResistance(cycle-1) / SystemicVascularResistance(phaseOne-1) ) ;
%         if R_systemic_vein(cycle) < Rsv_minimum
%             R_systemic_vein(cycle) = Rsv_minimum;
%         end
%     end
% end


 Qvein(t) = max((Pvein(t)- Right_Atrium(2,t-1))/R_systemic_vein(cycle),0);

 Pbnch_inp(:,t) = [Pseg(1,t) Pseg(2,t) Pseg(2,t) Pseg(6,t) Pseg(7,t)  Pseg(8,t) Pseg(9,t)]'; %auxiliary vector

 %Rba = Resistance of artery - 7#s - 1 # for each branch--> definied in new_const_file.m 
 % Rbx=c.Rba = [15.57 6.2 4.14 2.32 3.00 11.85 2.91 ]
 % c.Rba=Rbx*viscos_fac*exp(2.6*Hct_dt(t-1));
 % R_brnch_art(t,:)=R_branch_artery_starting*viscos_fac*exp(2.6*Hct_dt(t-1));
 R_brnch_art(t,:) = R_branch_artery_starting*mu_r;
 Qbnch_inp(1:N_branch,t) =  ((Pbnch_inp(1:N_branch,t) - Pbnch(1:N_branch,t))./R_brnch_art(t,1:N_branch)');
 
 R_brnch_art_tracker(t_heart,:)=R_brnch_art(t,:);
 Qbnch_inp_tracker(1:N_branch,t_heart)=Qbnch_inp(1:N_branch,t);
 
 % R_brnch_art(t,:)=R_branch_artery_starting*viscos_fac*exp(2.6*Hct_dt(t-1));
 % Qbnch_inp(1:N_branch,t) =  ((Pbnch_inp(1:N_branch,t) - Pbnch(1:N_branch,t))./R_brnch_art(t,1:N_branch)');

% original ---------------
%  c.Rbv=Rby*viscos_fac*exp(2.6*Hct(t));
%  Qbnch_out(:,t) = (( Pbnch(:,t)-Pvein(t))./c.Rbv');
% original ---------------

 %Rbv = Resistance of vein - 7#s - 1 # for each branch --> definied in new_const_file.m	Rby=c.Rbv = [7.27 2.91 1.94  1.12 1.45 5.82 1.45 ]
 % R_brnch_vein(t,:)=R_branch_vein_starting*viscos_fac*exp(2.6*Hct_dt(t-1));
 R_brnch_vein(t,:) = R_branch_vein_starting*mu_r;
 Qbnch_out(:,t) = (( Pbnch(:,t)-Pvein(t))./R_brnch_vein(t,1:N_branch)');
 
 R_brnch_vein_tracker(t_heart,:)=R_brnch_vein(t,:);
 Qbnch_out_tracker(:,t_heart)=Qbnch_out(:,t);
 % R_brnch_vein(t,:)=R_branch_vein_starting*viscos_fac*exp(2.6*Hct_dt(t-1));
 % Qbnch_out(:,t) = (( Pbnch(:,t)-Pvein(t))./R_brnch_vein(t,1:N_branch)');


% CV Thought:
% During trauma there is redistribution of blood to important organs to
% maintain perfusion? So do we change the resistances to match this?????
% Won't be perfect, but might be a way around this and maybe more
% accurate???

% https://journals.physiology.org/doi/pdf/10.1152/physrev.1983.63.4.1281
% The flow effect is large. It accounts for ~65% of the blood mobilized
% from the splanchnic bed during splanchnic nerve stimulation (49) and 40%
% of that of the intestine (88) in dogs. The splanchnic bed volume changes 0.19
% ml/kg tissue for each ml. kg-’ l min-’ change in blood flow (49), and the liver
% or intestinal blood volume changes -0.1 (29, 291). For the splanchnic bed
% of dogs in which perfusion pressure was changed, the flow effect was 0.43
% ml/kg volume change per ml l kg-’ l min-’ change in flow (49), a value much
% higher than that found when flow was the independent variable. The cause
% of this discrepancy between the two techniques-constant-flow versus constant-pressure perfusion -is unclear. For the whole body, the flow effect on
% volume is -0.25 ml/kg body wt for each ml. kg-‘*rnin-’ change in CO if
% reflexes are blocked, and the CVP is held constant with a venous return
% reservoir (257). Changes in volume in the heart and lungs account for ~0.05
% ml/kg per ml l kg-’ l min-‘, and changes in distension of the arterial bed
% during concomitant changes in arterial pressure account for ~0.08 ml/kg
% per ml. kg-’ l min-’ change in CO. W

 
 % Output pressure of pulmonary segment = 
 % ex. Pulm. artery @ t=2 faces the starting pressure of lungs (Pseg2) @
 % t=1
 % pulmonary vein faces the pressure of the Left Atrium (v.h(3,t-1).P)
 % Ppulm_out(:,t-1)= [Ppulm(2,t-1) Ppulm(3,t-1) v.h(3,t-1).P]';
 Ppulm_out(:,t-1) = [Ppulm(2,t-1) Ppulm(3,t-1) Left_Atrium(2,t-1)]';
 
 % Rp = Resistance of pulmonary system ->definied in new_const_file.m Rbz=c.Rp = [0.267 0.11 0.004]
% ------ original ----------------------- 
% c.Rp=[0.267 0.11 0.004];%[0.267, 0.11, 0.004];%original)0.267
% Rbz=c.Rp;
% c.Rp= Rbz*viscos_fac*exp(2.6*Hct(t));
% ------ original ----------------------- 
 R_pulm(t,:) = R_pulm_starting*mu_r;



% After troubleshooting the cvsimHeart modules -> The Volume becomes
% negative because Qi-v.h.Q is negative. v.h.Q is 0 (from previous cycle)
% and Qi is negative. Qi is defined as being equal to Qi = Qpulm(3,t-1)
% After one cycle -> Ppulm - Ppulm out in the 3rd segment becomes negative

%original -------
 % Qpulm(1:N_pulm,t) = (Ppulm(1:N_pulm,t)-Ppulm_out(1:N_pulm,t-1))./c.Rp';
%original -------

 Qpulm(1:N_pulm,t) = max( (Ppulm(1:N_pulm,t)-Ppulm_out(1:N_pulm,t-1))./R_pulm(t,1:N_pulm)',0);

   for pulm_index = 1:N_pulm
       % if (Qpulm_inp(pulm_index,t)- Qpulm(pulm_index,t-1))* SecPerBeatPerCycle(cycle) > Vpulm(pulm_index,t)
       if (Qpulm_inp(pulm_index,t)- Qpulm(pulm_index,t-1))* dt > Vpulm(pulm_index,t)
           % Qpulm(pulm_index,t) = Qpulm_inp(pulm_index,t)-(Vpulm(pulm_index,t)/ SecPerBeatPerCycle(cycle));
           Qpulm(pulm_index,t) = Qpulm_inp(pulm_index,t)-(Vpulm(pulm_index,t)/ dt);
       end 
   end

% CV - 4/5/25 ->
% We realized that Pdiastolic is based off an exponential that can quickly
% get to be unrealistically large (like >1e10) if L ventricular volume
% increases too much.
% Thinking through the issue we could either:
% 1. limit volume into LV (from flow into Left Atrium <- from flow from pulmonary segment).
% 2. Just limit ventricular volume/pressure (but might create a "clipping" artifact)


%4/7/25 -> Thinking through problem a bit more -> if max Cardiac output of
% an athelete is ~35L (per random google search) -> then max cardiac output
% is ~35000/60 = ~580 ml/sec
% So one thought is Qpulm of heart cycle would need to be integrated, but
% we can just do rolling sum of Qpulm_tracker

   Qpulm_tracker(:,t_heart) = Qpulm(:,t);

   % Qpulm_venous_cycle_sum(t_heart+1) = Qpulm_venous_cycle_sum(t_heart) + Qpulm_tracker(3,t_heart);
   Qpulm_venous_cycle_sum(t_heart+1) = Qpulm_venous_cycle_sum(t_heart) + dt*Qpulm_tracker(3,t_heart);
   Qpulm_venous_cycle_ttime(t) = Qpulm_venous_cycle_sum(t_heart+1);


   % First trying to limit pulmonary flow
% tmp -------
   if Qpulm_venous_cycle_sum(t_heart+1) > 120
      Qpulm_decay = 1;
      Qpulm(3,t) = Qpulm(3,t)*exp(-Qpulm_decay);   
      Qpulm_decay = 1+Qpulm_decay;
   end

   if Qpulm_venous_cycle_sum(t_heart+1) < 120
      Qpulm_decay=1;
   end
% tmp ----


if cycle >= equilibrationC
    Ppulm_baseline = Ppulm_avg(2,equilibrationC-5);
    % Ppulm_change=Ppulm(2,t) - Ppulm_baseline;
    Ppulm_change=Ppulm_avg(2,cycle-1) - Ppulm_baseline;

    BaselinePressure_for_table = -7.5748;
    NewPressure_for_interpolation = BaselinePressure_for_table + Ppulm_change;
    
    % CV (6/3/25): Added this line because when you run patients w/o
    % bleeding and with resuscitation -> some patients had decreasing pulm
    % pressure which eventually got "too low" for the Guyton table and
    % would return "NaN". However, in the interpolation these patients were
    % set to "0" for Volume2Transfer_3rdspace (see below) and so we don't
    % actually need a interpolation pressure and can just set it to the
    % minimum anyway
    if NewPressure_for_interpolation < -27.31
        NewPressure_for_interpolation = -27.31;
    end

    % PercentVolChange(cycle)=interp1(GuytonTable.FluidPressure, ...
    %     GuytonTable.FluidVolume, ...
    %     Ppulm_change, "linear") ;

    % faster -->
    PercentVolChange(cycle)=Grid_GuytonTable(NewPressure_for_interpolation) ;


% Lets assume it takes 5-10 sec for fluid to extravasate into ISF from
% lungs? Totally made up numbers....
    % time2transfer = 1e4;
    time2transfer = 1e3;
    % time2transfer = 1e2;
    % time2transfer = 10;
    HydrostaticPressScaling(cycle) = plasma_axial_hydrostatic_press_avg(cycle-1,1) / plasma_axial_hydrostatic_press_avg(equilibrationC-5,1);
    % For 5 sec that would be about -> 0.5ml/iteration -> (0.5/178)*100 = 0.2%
    % For 10 sec that would be about -> 0.2ml/iteration -> (0.2/178)*100 = 0.1%
    % But I also this this would scale slight with how "intense"
    % hydrostatic pressure is. So increased hydro press would == increased
    % thirdspacing

    Volume2Transfer_3rdspace = (PercentVolChange(cycle)/100) * Vpulm(2,t);
    if Volume2Transfer_3rdspace<0
        Volume2Transfer_3rdspace=0;
    end
    Volume2Transfer_3rdspace = Volume2Transfer_3rdspace * (dt) * (1/time2transfer) * HydrostaticPressScaling(cycle);

    % Transfer 3rd space volume into the pulmonary circuit (at the capillaries)
    Vpulm(2,t) = Vpulm(2,t) - Volume2Transfer_3rdspace;

    ThirdSpacing_Vol(t) = Volume2Transfer_3rdspace ; 
end

   % end_flow_module(cycle) = toc ;

%----------------------------------------
% ---------- End of Flows ----------
%------------------------------------------

% ------------------------------------------------------------------
% ------------------------------------------------------------------
%% Start of the Hemodynamic module from R with the "J_bleed" from matlab script
% ------------------------------------------------------------------
% ------------------------------------------------------------------

% ------------------------------------------------------------
% ------------------------------------------------------------
% ------ Bleeding Rate (J_bleed) determined by changes in Hemostatic factor and SBP ------
% ------------------------------------------------------------
% ------------------------------------------------------------

J_bleed(t) = J_bleed_avg(cycle);
% J bleed unit: ml/sec

% ------------------------------------------------------------
% ------------------------------------------------------------
% ------ Bleeding Rate determined by changes in Hemostatic factor and SBP ------
% ------------------------------------------------------------
% ------------------------------------------------------------

Total_blood_loss(t) = Total_blood_loss(t-1) + (J_bleed(t)*dt) ; % added dt to J_bleed
% Total_blood_loss(t) = Total_blood_loss(t-1) + (J_bleed(t)*SecPerBeatPerCycle(cycle)) ; % added dt to J_bleed


% end of bleeding calculations ----------------------------------

% end_bleeding_module(cycle) = toc ;


% --------------------------------------------------------
% --------------------------------------------------------
%% Start of the Resuscitation (dt) module
% --------------------------------------------------------
% --------------------------------------------------------

% ------------------------------------------------------------
% --------------------- Resus_dt MODULE -----------
% ------------------------------------------------------------

   if ((cycle < phaseTwo || cycle > phaseSix)) % cycle < 10min (pre EMS) or > 240min (pt recovered)
       J_res(t)=0; 
   else   
        % Calculate Infusion Rates (ml/sec) * (1/N)
        Crystalloid_infusion_rate_dt(t) = dt * (Prehospital_crystalloid_rate(cycle)+ER_crystalloid_rate(cycle)+OR_crystalloid_rate(cycle)) ;
        RBC_transfusion_rate_dt(t) = dt * RBC_transfusion_rate(cycle) ;
        Plasma_transfusion_rate_dt(t) = dt * Plasma_transfusion_rate(cycle);
        Platelet_transfusion_rate_dt(t) = dt * Platelet_transfusion_rate(cycle) ;
        Prehospital_CPD_rate_infused_dt(t) = dt * Prehospital_CPD_rate_infused(cycle) ; 
        Prehospital_AS_rate_infused_dt(t) = dt * (1/sectomin) * Prehospital_AS_rate_infused(cycle) ; 
        ER_CPD_rate_infused_dt(t) = dt * ER_CPD_rate_infused(cycle) ; 
        OR_CPD_rate_infused_dt(t) =  dt * OR_CPD_rate_infused(cycle) ; 
        ER_AS_rate_infused_dt(t) = dt * (1/sectomin) * ER_AS_rate_infused(cycle) ; 
        % ER_AS_rate_infused_dt(t) = dt * ER_AS_rate_infused(cycle) ; 
        OR_AS_rate_infused_dt(t) = dt * (1/sectomin) * OR_AS_rate_infused(cycle) ;         
        % OR_AS_rate_infused_dt(t) = dt * OR_AS_rate_infused(cycle) ;         
        CPD_rate_calculator_infused_dt(t) = Prehospital_CPD_rate_infused_dt(t) + ER_CPD_rate_infused_dt(t) + OR_CPD_rate_infused_dt(t) ;
        AS_rate_calculator_infused_dt(t) =  Prehospital_AS_rate_infused_dt(t) + ER_AS_rate_infused_dt(t) + OR_AS_rate_infused_dt(t) ;       
        Total_inert_fluid_transfused(t) = CPD_rate_calculator_infused_dt(t) + AS_rate_calculator_infused_dt(t) + Crystalloid_infusion_rate_dt(t) ;
        
        % Currently J_res takes into account "dt": J_res units: -> (ml*N^-1)
        J_res(t) = ( Total_inert_fluid_transfused(t) + RBC_transfusion_rate_dt(t) + Plasma_transfusion_rate_dt(t) ) ;
    end

    % --------------------------------
    % Total Volume Transfused --------
    % --------------------------------
    Total_vol_transfused(t) = Total_vol_transfused(t-1) + (J_res(t)) ; % added dt to J_bleed

    % End of resusictation module  -----------------------
    % end_resucitation_module(cycle) = toc ;

% ---------------------------------------------------------------------
% ---------------------------------------------------------------------
%% Start of Fluid Balance module: Total Body Water (TBW), ICF, ECF, NRBCF, 
% - ISF, Osmolarity, TBW_Osmoles, ICF_Osmoles, ECF_Osmoles, Dextrose -------
% ---------------------------------------------------------------------
% ---------------------------------------------------------------------

TBW(t) = TBW(t-1) + J_res(t) - J_bleed(t-1)*dt ;

% Split for readability:
TBW_Osmoles(t) = TBW_Osmoles(t-1) ;

% Step 2: Osmoles from Transfusion of Blood Products -------------
TBW_Osmoles(t) = TBW_Osmoles(t) + Osmolarity_initial * ( RBC_transfusion_rate_dt(t) + Plasma_transfusion_rate_dt(t) ) ;
TBW_Osmoles(t) = TBW_Osmoles(t) + CPD_Osmolarity*CPD_rate_calculator_infused_dt(t)+ AS_Osmolarity*AS_rate_calculator_infused_dt(t) ;

% Step 3: Osmoles from crystalloid -------------
% Crystalloid osmolarity is 286.44 mOsm/kg
% Ref: https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4791913/
% Crystalloid fluid therapy; Sumeet Reddy, Laurence Weinberg, and Paul Young
TBW_Osmoles(t) = TBW_Osmoles(t) + 286.44*Crystalloid_infusion_rate_dt(t)/1000 ;

% Step 4: Osmoles lost due to bleeding ------------
TBW_Osmoles(t) = TBW_Osmoles(t) - (dt*J_bleed(t-1))*Osmolarity(t-1) ;

Osmolarity(t) = TBW_Osmoles(t)/TBW(t) ;



% ---------------------------------------------------------------
% ---- Calculate Coag Factor Consumption for this cycle ---------
% ----------------------------------------------------------------

% exponentialScalingFact = (1/N)*J_bleed_avg(cycle)*exp(-lambda*cycle);
exponentialScalingFact = 0.05*(1/N)*J_bleed_avg(cycle)*exp(-lambda*cycle);

Colloid_loss_CONSUMPTION = 0; 
RBCF_loss_CONSUMPTION = exponentialScalingFact*(RBCF_Consump_factor * (J_bleed_initial*sectomin/135) ); % across timepoints is ~30-90% -> 15*exp(-0.01*i)*Bleeding_rate[1]/135
Fibrinogen_loss_CONSUMPTION = exponentialScalingFact*FibrinoConsump_factor*(J_bleed_initial*sectomin/135); % across timepoints is ~30-90% -> 60*exp(-0.01*i)*Bleeding_rate[1]/135
Plasma_loss_CONSUMPTION = exponentialScalingFact*(PlasConsump_factor * (J_bleed_initial*sectomin/135) ); % across timepoints is ~30-90% -> 40*exp(-0.01*i)*Bleeding_rate[1]/135
Platelet_loss_CONSUMPTION = exponentialScalingFact*(PltConsump_factor)*(J_bleed_initial*sectomin/135); % across timepoints is ~30-90% -> 2*10^10*exp(-0.01*i)*Bleeding_rate[1]/135


RBCF_loss_CONSUMPTION_dt(t) = RBCF_loss_CONSUMPTION;
Fibrinogen_loss_CONSUMPTION_dt(t) = Fibrinogen_loss_CONSUMPTION;
Plasma_loss_CONSUMPTION_dt(t) = Plasma_loss_CONSUMPTION;
Platelet_loss_CONSUMPTION_dt(t) = Platelet_loss_CONSUMPTION;
% ---------------------------------------------------------------
% ---- Calculate Coag Factor Consumption for this cycle ---------
% ----------------------------------------------------------------

BloodVolumeLossIteration = (dt*J_bleed(t-1))/(Vpl(t-1)+RBCF(t-1)) ;
BloodVolumeLossIteration_dt(t) = BloodVolumeLossIteration;

% RBCF -> Red Blood Cell Fluid Compartment
RBCF_loss(t) = RBCF(t-1) * BloodVolumeLossIteration + RBCF_loss_CONSUMPTION ;


RBCF(t) = RBCF(t-1) + RBC_transfusion_rate_dt(t) - RBCF_loss(t) ;
RBCF_Osmoles(t) = RBCF_Osmoles(t-1) + RBC_transfusion_rate_dt(t)*RBCF_Osmolarity_initial - RBCF_loss(t)*RBCF_Osmolarity(t-1) ;
RBCF_Osmolarity(t) = RBCF_Osmoles(t)/RBCF(t) ;

if isnan(RBCF_loss(t)) || isnan(RBCF(t)) || isnan(RBCF_Osmoles(t)) 
    "pause"
end

    if (cycle > phaseTwo && cycle <= phaseThree) % if(i>10 & i<=30)
        Hb_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(3,cycle)/Prehosp_flowspeed) ;
        Hb_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(3,cycle)/Prehosp_flowspeed) ;
    elseif (cycle > phaseThree && cycle <= phaseFour) % else if(i>30 & i<=60)
        Hb_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(3,cycle)/ED_flowspeed) ;
        Hb_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(3,cycle)/ED_flowspeed) ;
    elseif (cycle > phaseFour && cycle <= phaseFive) % else if(i>60 & i<=81)
        Hb_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(3,cycle)/OR_flowspeed) ;
        Hb_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(3,cycle)/OR_flowspeed) ;
    elseif (cycle > phaseFive && cycle <= phaseSix) % else if(i>160 & i<=240)
        Hb_CCT = (pulse_blood_expanded(cycle,1)*rbcprodnum(3,cycle)/Recovery_flowspeed) ;
        Hb_WB = (pulse_blood_expanded(cycle,4)*wbprodnum(3,cycle)/Recovery_flowspeed) ;
    %elseif (cycle > phaseSix)
    %    Hb_gain(cycle) = 0 ;
    end
        Hb_gain(cycle) = Hb_CCT + Hb_WB ;

    Hb_gain_dt(t) = dt * (1/sectomin) * Hb_gain(cycle); % Ranges from ~5-11 per/min in R script    
    Hb_loss(t) = RBCF_loss(t)*Hb_pool(t-1)/RBCF(t-1) ;
    Hb_pool(t) = Hb_pool(t-1) + Hb_gain_dt(t) - Hb_loss(t) ;   


    % -----------------------------------------------------------------
    % -----------------------------------------------------------------
    %% Fluid Balance across the Capillary - Starling Equation
    % in Fluid Balance Section calculated Starling Equation parameters
    % taking starling equation -> J = K * Pe = K * [delta(hydrostatic Pressure) - delta(osmotic pressure) ]
    % -----------------------------------------------------------------
    % -----------------------------------------------------------------



% -------------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------------
% Calculate the change in colloid concentration and oncotic pressure --------
% -------------------------------------------------------------------------------------------
% -------------------------------------------------------------------------------------------
% Following Himeno 2015

% Constants defined in the constant module

% Volume of a capillary and constant K (K_CapPerm) are calcualeted above after r_capillary changes (~4300)

% calculations for each variable where we need "i=1"

% ----------------------------------------------------
% ------------- Used in new oncotic pressure calculation -----------------
% ---------------------------------------------------

r_capillary_onc(t) = r_capillary(cycle)*cmtomm ;

Volume_capillary(t) = pi * (cap_length_onc_mm) * (r_capillary_onc(t))^2 ; % in ul

v_capillary_cmPersec = Qb(cycle) / (pi * (r_capillary(cycle)^2)) ; % cm/sec

% v_capillary_mmPersec = (cmtomm) * v_capillary_cmPersec ;
v_capillary_mmPersec = dt*(cmtomm) * v_capillary_cmPersec ;
% v_capillary_mmPersec = (cmtomm/sectoms) * v_capillary_cmPersec ;

% K = permeability of the capilary (ul / ms / mmHg / mm ) 
% Himeno: K(1) ~ 1.26 × 10e10 μL/mmHg/ms/mm -> (ul^1, mm^-1, ms^-1)
% K(1) = 1.7112e-07 ul/mmHg/s/mm | 1.7112e-10 μL/mmHg/ms/mm
% K_CapPerm(cycle) = ((Volume_capillary(cycle) * (1-Hct(cycle)) * 1/(200)) / ( ((cap_length_onc_mm)/(2*VelocityCapBloodFlow(cycle))) * 8)) * (2/(cap_length_onc_mm)) ;
% K_CapPerm(cycle) = ((Volume_capillary(cycle) * (1-Hct_avg(cycle)) * 1/(200*sectomin)) / ( ((cap_length_onc_mm)/(2*VelocityCapBloodFlow(cycle))) * 8)) * (2/(cap_length_onc_mm)) ;
% CV: 9/1/24: K_capperm -> Changed so that  K_capPerm of Himeno with Jamal's Qb as the changing velocity of flow

% Volume_capillary -> ul; 
% VelocityCapBloodFlow -> converted to mm/s ; 
% cap_length_onc_mm -> mm
K_cap_numerator = Volume_capillary(t) * (1-Hct_dt(t-1)) * (1/200) ;
K_cap_denom = 8 * (cap_length_onc_mm)/(2*v_capillary_mmPersec) ;
K_CapPerm(t) = dt*(2/cap_length_onc_mm) * K_cap_numerator / K_cap_denom ;
% K_CapPerm(t) = dt* ((Volume_capillary(t) * (1-Hct_dt(t-1)) * 1/(200)) / (((cap_length_onc_mm)/(2*v_capillary_mmPersec * 8)) * (2/(cap_length_onc_mm))) ;

% K_capperm2 = unit corrected K_capPerm to get a constant that will allow NFR = K * Je 
% K_CapPerm_mlPersecmmHgcm(cycle) = ( (Volume_capillary_ml(cycle) * (1-Hct(cycle)) * 1/(200)) / ( ((cap_length)/(2*v_capillary_cmPersec)) * 8)) * (2/(cap_length)) ;
% K_CapPerm_mlPersecmmHgcm(t) = K_CapPerm(t) *(cmtomm/uLtomL) *(1/100) ;

% ----------------------------------------------------
% ------------- Used in new oncotic pressure calculation -----------------
% ---------------------------------------------------

    % --------------------
    % ------ Step 1 ------
    % --------------------
    % ISF hydrostatic pressure along a capillary calculated previously in script (~line 3000)

    % RelativeISF=V_I(t-1)/V_ISF_initial;
    % ISF_P(t) = -3.139*exp(1-(RelativeISF/0.12)) + 3.61*(RelativeISF) - (5.6964) ; 
    
    % Fix typo in ISF_P == 9/1/26
    RelativeISF         = V_I(t-1)/V_ISF_initial;
    One_Minus_Rel_ISF   = 1-(RelativeISF);
    ISF_P(t)            = -3.139*exp(One_Minus_Rel_ISF/0.12) + 3.61*(RelativeISF) - (5.6964) ; 

    % J_lymph_avg = lymph flow (unit: ml/sec -> but *dt so actually ml*N^-1)
    % J_lymph_avg(cycle+1) = scaling_fact * (1/ (0.06 * exp(ISF_P(cycle+1)/2.16) + 0.015 * exp(ISF_P(cycle+1)/4.5) ) ) ; 
    % J_lymph_avg(t) = scaling_fact * (1/ (0.06 * exp(ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5) ) ) * 1/cap_length_onc_mm ; 
    % J_lymph_at_capillary(t) = dt * scaling_fact_ulpersec * (1/ (0.06 * exp(ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5) ) ) * 1/cap_length_onc_mm ; 
    % J_lymph_at_capillary(t) = dt * scaling_fact * (1/ (0.06 * exp(ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5) ) ) * 1/cap_length_onc_mm ; 
    % J_lymph_at_capillary(t) = dt * scaling_fact * (1/ (0.06 * exp(-ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5) ) ) * 1/cap_length_onc_mm ; 
    
    % ******************************************************************
    % ** Himeno et. al 2016, eq. 12 DOES NOT have a negative sign before
    % -ISF_P. However revieweing Taylor et al., 1973 (The Interaction between Intracapillary and Tissue Forces
    % in the Overall Regulation of Interstitial Fluid Volume) ---> Fig. 5
    % does not match the Himeno equation.In fact you need a negative ISF_P
    % to get the 2 relative ISF at a max of Pt ~0-2. This has been
    % addressed in our methods and is now included as an additional
    % supplemental figure.
    % We are also unable to get the asymptotic look of this curve as shown in
    % Taylor et al. 1973. So we are institutitng a clamp on this so that we
    % match this curve exactly.
    % ******************************************************************
    denom = 0.06 * exp(-ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5);
    J_lymph_at_capillary(t) = dt * scaling_fact * (1/denom) * 1/cap_length_onc_mm ; 
    Relative_LypmhFlow(t) = J_lymph_at_capillary(t) / J_lymph_forRel_Lymph;

    if Relative_LypmhFlow(t) >= 22.5
        Relative_LypmhFlow(t) = 22.5;
        J_lymph_at_capillary(t) = Relative_LypmhFlow(t) * J_lymph_forRel_Lymph;
    end





    % --- unit: J_lymph_at_capillary (ul * mm^-1 * N^-1)

    % J_lymph_avg(cycle+1) = 0 ;
    % 48000 miles = 7724851200 cm
    % J_lymph = lymph flow per time step dt ( unit: ml/(sec*N) )
    
    % ---------------
    % J_lymph(t)=J_lymph_at_capillary(t)*numberofCapillaries*cap_length; % ~1.2e-5
    % Dimensional clearance: [uL/mm] * [count] * [mm] = [uL]
    J_lymph(t)=J_lymph_at_capillary(t)*numberofCapillaries*cap_length_onc_mm; % ~1.2e-5
    % J_lymph(t)=0;
    % ---------------


    % --------------------------------------------------
    % ------ Step 1: Boundary Condition where i=1 ------
    % --------------------------------------------------

    for i=1
        % Step 1: Calculate new hydrostatic pressure
        plasma_axial_hydrostatic_press(t,i) = Pbnch_tot(t) + (Pvein(t)-Pbnch_tot(t))*axial_distance(i)/(cap_length_onc_mm) ;
        
        % Step 2: Calculate change in Capillary segment volume
        boundary_vpl_xminus1=Volume_capillary(t-1)*(1/capillary_segments_oncotic) ; 
        del_Vpl_axial(t,i) = 1 * ( ( (-1*(Vpl_axial(t-1,i) - boundary_vpl_xminus1))/(deltax))*v_capillary_mmPersec - jvC(t-1,i) ) ;   
        % del_Vpl_axial(t,i) = dt*1 * ( ( (-1*(Vpl_axial(t-1,i) - boundary_vpl_xminus1))/(deltax))*v_capillary_mmPersec - jvC(t-1,i) ) ;   
                                   %  (ul / mm) * (mm/s) - (ul*mm^-1*s^-1)
        Vpl_axial(t,i) = Vpl_axial(t-1,i) + del_Vpl_axial(t,i) ;
        
        % Step 3: Calculate change in capillary segment protein
        % boundary_qpl_xminus1=(Cpl_onc(t-1)*ugtog/dLtouL)*(Vpl_axial(t-1,1)) ;
        boundary_qpl_xminus1=Cpl_body(t-1)*Vpl_axial(t-1,1) ; 
        % Cpl_on = ug/ul * Vpl (ul) = ug

        del_qpl(t,i) = ( (-1*(qpl(t-1,i)-boundary_qpl_xminus1)/deltax)*v_capillary_mmPersec - jqc(t-1,i) );

        % Step 3b: Calculate change in capillary segment protein concentration      
        qpl(t,i) = qpl(t-1,i) + del_qpl(t,i) ;
        Cpl_axial(t,i) = qpl(t,i) / Vpl_axial(t,i) ; % ug/ul
        Pprot_pl_axial(t,i)= 0.157 * (Cpl_axial(t,i)) + ( 3.2e-3 * (Cpl_axial(t,i)) ^2 ); % plasma oncotic pressure    
        
        % Step 4: Calculate protein flux carried by large pore system
        % jqc(t,i) = Gp * (Cpl_axial(t,i) - (C_I_onc(t)*ugtog/dLtouL)) + jvC(t-1,i) * (C_I_onc(t)*ugtog/dLtouL) * R_ContaminRatio ; % reabsorption   
        if jvC(t-1,i) < 0
            % Reabsorption
            jqc(t,i) = Gp * (Cpl_axial(t,i) - C_I_body(t)) + jvC(t-1,i) * C_I_body(t) * R_ContaminRatio ; % reabsorption
            % jqc(t,i) = dt * ( Gp * (Cpl_axial(t,i) - (C_I_onc(t)*ugtog/dLtouL)) + jvC(t-1,i) * (C_I_onc(t)*ugtog/dLtouL) * R_ContaminRatio ) ; % reabsorption
        elseif jvC(t-1,i) > 0
            % Filtration:
            jqc(t,i) = Gp * (Cpl_axial(t,i) - C_I_body(t)) + jvC(t-1,i) * (Cpl_axial(t,i)) * R_ContaminRatio ; % reabsorption
            % jqc(t,i) = dt * ( Gp * (Cpl_axial(t,i) - (C_I_onc(t)*ugtog/dLtouL)) + jvC(t-1,i) * (Cpl_axial(t,i)) * R_ContaminRatio ) ; % reabsorption
            % Gp = 1.13 × 10−11 μL/ms/mm -> Protein permeability of large pore system 
            % R_ContaminRatio = 0.01555Contamination ratio of protein in the serum filtrate
        end

        % Step 5: Calculate NFR across segment
        jvC(t,i) = K_CapPerm(t) * ( (plasma_axial_hydrostatic_press(t,i)-ISF_P(t)) - (Pprot_pl_axial(t,i) - Pprot_I_onc(t)) ) ;
        % jvC(t,i) = dt * K_CapPerm(t) * ( (plasma_axial_hydrostatic_press(t,i)-ISF_P(t)) - (Pprot_pl_axial(t,i) - Pprot_I_onc(t)) ) ;
    end


    % --------------------------------------------------------------------------------------------
    % Calculate new amount of protein given updated concentration of "whole blood" and new volume
    % --------------------------------------------------------------------------------------------
    % qpl(t,1) = (Cpl_onc(t)*ugtog/dLtouL)*(Vpl_axial(t,1));  % ug
    qpl(t,1) = Cpl_body(t)*(Vpl_axial(t,1));  % ug
    % Q_ISF(cycle) = (C_I_onc(cycle)*ugtog/dLtouL) * (V_I_avg(cycle)*uLtomL) ; % ug


    % ----------------- Speeded up / Vectorized Version ----------------
    
    % ------ Step 2: Plasma hydrostatic pressure along a capillary --------
    plasma_axial_hydrostatic_press(t,cap_seg_onc_indx_pos2) = Pbnch_tot(t) + (Pvein(t)-Pbnch_tot(t)) * axial_distance(cap_seg_onc_indx_pos2) / cap_length_onc_mm;
    % ------ Step 3: Calculate the oncotic pressure of plasma -------------
    del_Vpl_axial(t,cap_seg_onc_indx_pos2) = 1 * ( (-1*(Vpl_axial(t-1,cap_seg_onc_indx_pos2) - Vpl_axial(t-1,cap_seg_onc_indx_pos2-1))/(deltax))*v_capillary_mmPersec - jvC(t-1,cap_seg_onc_indx_pos2) ) ;
    
    Vpl_axial(t,cap_seg_onc_indx_pos2) = Vpl_axial(t-1,cap_seg_onc_indx_pos2) + del_Vpl_axial(t,cap_seg_onc_indx_pos2) ;
    % calculate new amount of protein within a capillary using Eq. 14:
    del_qpl(t,cap_seg_onc_indx_pos2) = 1 * ( (-1*(qpl(t-1,cap_seg_onc_indx_pos2)-qpl(t-1,cap_seg_onc_indx_pos2-1))/deltax)*v_capillary_mmPersec - jqc(t-1,cap_seg_onc_indx_pos2) );
    qpl(t,cap_seg_onc_indx_pos2) = qpl(t-1,cap_seg_onc_indx_pos2) + del_qpl(t,cap_seg_onc_indx_pos2) ;
    % Plasma protein concentration (ug/ul) - calculate axial concentration and axial oncotic pressure
    Cpl_axial(t,cap_seg_onc_indx_pos2) = qpl(t,cap_seg_onc_indx_pos2) ./ Vpl_axial(t,cap_seg_onc_indx_pos2);  
    % Calculate the oncotic pressure of plasma
    Pprot_pl_axial(t,cap_seg_onc_indx_pos2) = 0.157 * Cpl_axial(t,cap_seg_onc_indx_pos2) + 3.2e-3 * Cpl_axial(t,cap_seg_onc_indx_pos2).^2;
    
    % Protein flux - same physics branch as before, just applied with logical masks
    reabs = jvC(t,cap_seg_onc_indx_pos2) < 0;   % reabsorption
    filt  = jvC(t,cap_seg_onc_indx_pos2) > 0;   % filtration    
    jqc(t,cap_seg_onc_indx_pos2(reabs)) = Gp * (Cpl_axial(t,cap_seg_onc_indx_pos2(reabs)) - C_I_body(t)) + jvC(t,cap_seg_onc_indx_pos2(reabs)) * C_I_body(t) * R_ContaminRatio;
    jqc(t,cap_seg_onc_indx_pos2(filt))  = Gp * (Cpl_axial(t,cap_seg_onc_indx_pos2(filt))  - C_I_body(t)) + jvC(t,cap_seg_onc_indx_pos2(filt))  .* Cpl_axial(t,cap_seg_onc_indx_pos2(filt)) * R_ContaminRatio;
    
    % --------- Step 4: Calculate the oncotic pressure of ISF -------------
    FluidConvectionTmp = jqc(t,cap_seg_onc_indx)*deltax ; % Used in ISF

    % Fix typo in ISF_P == 9/1/26
    % JqC(t) = (1/(cap_length_onc_mm)) * sum(FluidConvectionTmp(:,2)) ; 
    JqC(t) = (1/(cap_length_onc_mm)) * sum(FluidConvectionTmp(2:end)) ; 
    
    % JqLF -> Protein flux carried by lymph flow at time (t); JqLF -> μg/ms/mm
    JqLF(t) = J_lymph_at_capillary(t) * C_I_body(t) ; % flux of protein  = flow rate * concentration
    del_Q_ISF(t) = (JqC(t-1) - JqLF(t-1)) ;
    Q_ISF(t) = Q_ISF(t-1) + numberofCapillaries*del_Q_ISF(t) ;
    % Interstital Oncotic Pressure: mmHg
    Pprot_I_onc(t)= 0.157 * (Q_ISF(t))/(V_I(t-1)*uLtomL) + ( 3.2e-3 * (Q_ISF(t)/(V_I(t-1)*uLtomL))^2 ); % plasma oncotic pressure 
    % vectorized above loop for improved speed:
    EffectivePressure_axial(t, cap_seg_onc_indx_pos2) =  (plasma_axial_hydrostatic_press(t, cap_seg_onc_indx_pos2) - ISF_P(t)) - (Pprot_pl_axial(t, cap_seg_onc_indx_pos2) - Pprot_I_onc(t));
    jvC(t, cap_seg_onc_indx_pos2) = K_CapPerm(t) .* EffectivePressure_axial(t, cap_seg_onc_indx_pos2);
    jvpl(t, cap_seg_onc_indx_pos2) = (Vpl_axial(t, cap_seg_onc_indx_pos2) ./ deltax) .* v_capillary_mmPersec .* (1 / cap_length_onc_mm); 
    jvpl(t,cap_seg_onc_indx) = (Vpl_axial(t,cap_seg_onc_indx) / deltax) * v_capillary_mmPersec / cap_length_onc_mm;
    
    % ----------------- Speeded up / Vectorized Version ----------------



% Jvpl(t) = (1/(cap_length_onc_mm))*sum((jvpl(t,1:capillary_segments)*deltax),2) ;
Jvpl(t) = (1/(cap_length_onc_mm))*sum((jvpl(t,1:capillary_segments)*deltax)) ;


% Volumetric_Flow_rate = Jvpl(cycle)*Volume_capillary(cycle); % (ul/ms/mm)
% r_capillary_onc(t) = r_capillary_onc(1) ;
% VelocityCapBloodFlow(cycle+1) = (VelocityCapBloodFlow(cycle))/( (r_capillary_onc(cycle))^4 )*(r_capillary_onc(cycle+1))^4 ;


% with delta p_cap of 12 -> r_cap_onc = 0.029 | pcap = 20 -> r_cap = 0.008
% r_capillary_onc(cycle+1) = ( (Volumetric_Flow_rate * 8 * viscos_fac * cap_length_onc_mm) / (pi * delta_P_cap) ) ^ (1/4) ;
% VelocityCapBloodFlow(cycle+1) = (VelocityCapBloodFlow(cycle))/( (r_capillary_onc(cycle))^4 )*(r_capillary_onc(cycle+1))^4 ;
% viscos_fac_onc = 

% r_capillary(1) = 0.000324
% r_capillary(cycle+2) = ( (8 * viscos_fac * cap_length) / (pi*R_bleed(cycle+2)) ) ^ (1/4) ;
% if R_bleed = 12 -> 0.21 || if R_bleed = 120 = 0.119 || R_bleed = 1200 =
% 0.067

% --------------------------------------------------------------------
% ----- Step 6: Sum over length of capillary to track changes in -----
% ----- filtration & Blood/ISF Volumes 
% --------------------------------------------------------------------

% jvC -> Transcapillary fluid flux at axial position (xi) and time (cycle)
% Eq. 6 -> The integration of the fluxes is calculated by the following
% discretized equation using the term, Jv,c(cycle) (μL/ms/mm)
% Total transcapillary fluid flux ul/ms = ml/s
% JvC = flux per unit capillary length -> used to estimate average flux per unit length. Then estimate total flux using total length of capillaries
Average_fluid_flux_perCapLength_JvC(t) = (1/(cap_length_onc_mm))*sum(jvC(t,1:capillary_segments)*deltax) ; % Calculate the filtrattion 

% NFR_body(t+1) = numberofCapillaries*NFR_Himeno(t) ; % average amount of fluid exchange per each step of time unit "t"
% NFR_body(t+1) = 100*numberofCapillaries*NFR_Himeno(t) ; % average amount of fluid exchange per each step of time unit "t"
NFR_body(t+1) = Average_fluid_flux_perCapLength_JvC(t) * numberofCapillaries * cap_length ; 
% NFR_body(t+1) = (1/10) * Average_fluid_flux_perCapLength_JvC(t) * numberofCapillaries * cap_length ; 


% % Using Google Gemini for idea generation ---- 9/17/26 -----
% % ----------------------------------
% % ------ Version 2.0 code??? -------
% % Based on microcirculatory literature during progressive hemorrhagic shock (e.g., Sheng et al., 2014, Tsai et al., 2004), 
% % perfusion shuts down non-linearly below systemic autoregulatory thresholds ~MAP 65.
% % --- Initialization (Run once before time loop) ---
% % MAP_nodes = [0, 20, 30, 40, 50, 60, 70, 80, 120];
% % FCD_nodes = [0.05, 0.05, 0.15, 0.30, 0.55, 0.80, 0.95, 1.00, 1.00];
% % Construct fast 1D linear interpolator with flat extrapolation
% % Grid_FCD = griddedInterpolant(MAP_nodes, FCD_nodes, 'linear', 'nearest');
% 
% 
% % Step 1 ----- Regional Multi-Organ NFR coupling
% % --- Organ-specific distributions across the 7 branches ---
% % Capillary fraction per branch (must sum to 1.0)
% cap_fraction_branch = [0.05, 0.20, 0.25, 0.20, 0.10, 0.15, 0.05]';
% 
% % Heterogeneous Hydraulic Permeability Scaling Factor (relative to baseline K_CapPerm)
% % Splanchnic/Renal beds have higher effective conductivity than Skeletal muscle
% K_organ_scale = [1.0, 0.8, 2.5, 5.0, 1.5, 0.8, 1.0]'; 
% 
% % Pre-calculate branch capillary counts
% N_cap_branch = numberofCapillaries * cap_fraction_branch;
% 
% % Step 2 -----------
% % Organ-specific FCD scaling relative to MAP
% % Branch 1 (Coronary/Carotid) stays open longer; Branch 3/4 (Splanchnic/Renal) constrict faster
% FCD_branch = zeros(N_branch, 1);
% FCD_global  = Grid_FCD(MAP(cycle));
% 
% FCD_branch(1)   = min(1.0, FCD_global * 1.20); % Autoregulated protection
% FCD_branch(2:7) = FCD_global .* [0.9; 0.6; 0.5; 0.7; 0.9; 0.9]; % Sympathetic shutoff
% 
% % Step 3: Compute Branch-Specific Transcapillary Filtration
% % --- Multi-Organ NFR Vectorized Calculation ---
% % Hydrostatic pressure per branch capillary bed (approx. halfway between branch and vein)
% P_cap_branch = Pbnch(:,t) - 0.5 * (Pbnch(:,t) - Pvein(t));
% 
% % Effective Transcapillary Hydrostatic Gradient per branch
% Delta_P_branch = P_cap_branch - ISF_P(t);
% 
% % Oncotic Pressure Gradient (Plasma - ISF)
% Delta_Pi_branch = Pprot_pl_axial(t, end) - Pprot_I_onc(t); 
% 
% % Net filtration flux per unit capillary length for each branch (uL / ms / mm)
% JvC_branch = (K_CapPerm(t) .* K_organ_scale) .* (Delta_P_branch - Delta_Pi_branch);
% 
% % Integrate over active capillary density per organ bed
% NFR_branch = JvC_branch .* (N_cap_branch .* FCD_branch .* cap_length);
% 
% % Whole-body Macro NFR is the sum across all organ beds
% NFR_body(t+1) = sum(NFR_branch);
% 
% 
% % Update global systemic blood volume (ml or uL depending on script units)
% Calculated_blood_volume(t) = Calculated_blood_volume(t-1) - NFR_body(t+1) * dt + J_lymph(t);
% 
% % Interstitial Volume tracking
% V_I(t) = V_I(t-1) + NFR_body(t+1) * dt - J_lymph(t);
% 
% 
% % FunctionalCapillaryDensity(t) = Grid_FCD(MAP(cycle)) * numberofCapillaries * cap_length;
% % NFR_body(t+1) = Average_fluid_flux_perCapLength_JvC(t) * FunctionalCapillaryDensity(t);
% 
% % ------ Version 2.0 code??? -------
% % ----------------------------------







% Then new concentration after new volume changes and protein amount changes 
% C_I_onc(cycle+1) = Q_ISF(cycle) / V_I_avg(cycle) ;
% Cpl_onc(cycle+1) = sum(qpl(cycle,1:capillary_segments_oncotic),2) / sum(Vpl_axial(cycle,1:capillary_segments_oncotic),2) ;

% CASEY MODIFIED equation  -----> TRANSFUSION ACCOUNTED FOR
% Calculate new concentration of protein given updated protein from "blood products"
% Colloid_loss_rate_avg(cycle) = sum(Colloid_loss_rate(1:N)) /N ;
% Colloid_loss_rate_avg(t) = (dt*J_bleed(t-1))*(Colloid_compartment(t-1)/(RBCF(t-1) + Vpl(t-1))) ; 

dV_Isf_dt = Average_fluid_flux_perCapLength_JvC(t) - J_lymph_at_capillary(t) ;
V_ISF_onc(t) = V_ISF_onc(t-1) + dV_Isf_dt ; % average amount of fluid exchange per each step of time unit "t"
V_I_body(t+1) = numberofCapillaries*dV_Isf_dt ; % average amount of fluid exchange per each step of time unit "t"
% V_I(t) = V_I_body;


% if Vpulm > some value -> say 1.5 * Vpulm
%     track 3rdspace variable -> 3rdspace Vol = 3rdSpaceVol + Vpulm-Vpulm diff(t)
%     Vpulm - Vpulm(1) = some value
%     V_ISF_onc  + volume diff
%     Vplasma - volume diff
% end



% ----------------------------------------------------------
% ----------------------------------------------------------
% ------- Calculate the Total Protein in the Blood --------
% --------------------------------------------------------
% --------------------------------------------------------

% jqc(t,i) = Gp * (Cpl_axial(t,i) - C_I_onc(t)) + jvC(t-1,i) * Cpl_axial(t,i) * R_ContaminRatio ; % reabsorption

% if cycle > phaseThree
%     Gp = 1.13e-11*dt*sectoms * exp(-lambda_decay * cycle) ; % -> ul/ms/mm == ul * s^-1 * mm^-1
% end

% ---------------------------------------------------
% -- Step 1: Calculate the Total Protein in the Plasma ------
% ----------------------------------------------------
% Variables and units:
% Cpl_onc, Plasma protein concentration: in ug/ul
% Total_blood_protein: units of g / ml * ml = g
% JqLF: Lymphatic flow, ul * s^-1 * mm^-1
% JqC: Total protein flux carried by large pore system by diffusion and fluid convection, ug * s^-1 * mm^-1

% Total_blood_protein(t) =  Cpl_onc(t)*(ugtog/dLtomL)*Vpl(t-1) ;
Total_blood_protein(t) =  Cpl_body(t)*(uLtomL/ugtog)*Vpl(t-1) ;

% ---------------------------------------------------
% -- Step 2: Add the protein that came into the blood from the lymph ------
% ----------------------------------------------------
    % Pirkle & Gann, 1975
    % Table 1: "Control values for model variables"
    % L = total lymphatic fluid return rate; it is a function of P_I, muscular activity, etc., ml/min-kg
    % L = 0.02 ml/min-kg -> assuming 4L/day lymph flow -> 4000/24/60/60 -> 0.04ml/s
% Total_blood_protein(t) =  Total_blood_protein(t) + J_lymph_avg(t)*C_I_onc(t)*(ugtog)/(dLtomL) ;
% Total_blood_protein(t) =  Total_blood_protein(t) + J_lymph_avg(t)*C_I_onc(t)*(ugtog)/(dLtomL) ;
% Total_blood_protein(t) =  Total_blood_protein(t) + J_lymph(t)*C_I_onc(t)*(ugtog)/(dLtomL) ;
Total_blood_protein(t) =  Total_blood_protein(t) + J_lymph(t)*C_I_body(t)*(uLtomL/ugtog) ;
% C_I converted to g/ml here
% J_lymph in ml/N
% units of ml/N * ug/ml = ug/N * 1N = ug

% ---------------------------------------------------
% -- Step 2b: Subtract protein lost through filtration/large pore system ------
% ----------------------------------------------------
% Total_blood_protein(t) =  Total_blood_protein(t) - 5e7*JqC_avg(t) ;
% Total_blood_protein(t) =  Total_blood_protein(t) - JqC_avg(t)*numberofCapillaries*(1/ugtog) ;
Total_blood_protein(t) =  Total_blood_protein(t) - JqC_avg(t)*(1/ugtog)*numberofCapillaries*cap_length ;

% FluidConvectionTmp = jqc(t,1:capillary_segments_oncotic)*deltax ; % Used in ISF
% JqC(t) = (1/(cap_length_onc_mm)) * sum(FluidConvectionTmp(:,2)) ; 

% ---------------------------------------------------------------------
% -- Step 3: Calculate the protein that is lost from Bleeding: ------
% ----------------------------------------------------------------------

% units of ug/ml * ml/N = ug/N * 1N = ug
if cycle > 1
    % Protein_lost_bleeding(t) = Cpl(t)*(ugtog/dLtomL)*(Total_blood_loss(t)-Total_blood_loss(t-1)) ;
    % Protein_lost_bleeding(t) = Cpl_onc(t)*(ugtog/dLtomL)*(Total_blood_loss(t)-Total_blood_loss(t-1)) ;
    % Protein_lost_bleeding(t) = Cpl_onc(t)*(uLtomL/ugtog)*(Total_blood_loss(t)-Total_blood_loss(t-1)) ;
    Protein_lost_bleeding(t) = Cpl_body(t)*(uLtomL/ugtog)*(J_bleed(t)*dt) ;
end
% Protein_lost_bleeding(cycle) = ( Colloid_loss_rate_avg(cycle)*Vpl_avg(cycle) + NFR_avg(cycle)*0 );
% ^^^above: ~3e-7 
% Protein_lost_bleeding(cycle) = numberofCapillaries*( Colloid_loss_rate_avg(cycle)*Vpl_avg(cycle) + NFR_avg(cycle)*0 ) ;
% ^^^ above ~2000

% ---------------------------------------------------------------------
% -- Step 4: Calculate the protein that is protein gained from transfusion ------
% ----------------------------------------------------------------------
% CV-1/24/25 -> Calculations changed from J_res to Plasma_transfusion rate 
% I think i may have been adding more protein due to "J_res" including
% volume from RBC transfusion as well!

% 60-80 g/L per unit of blood product
% https://www.ncbi.nlm.nih.gov/books/NBK204/#:~:text=The%20normal%20serum%20protein%20level,remainder%20is%20the%20total%20globulins.
% units of ug/ml * ml/N = ug/N * 1N = ug (per each iteration)

% ---- Protein from Whole blood ------
Protein_from_wholeblood(t) = dt*(1/sectomin)*Plasma_FlowRate_WB * (1/dLtomL) * pulse_blood_expanded(cycle,4)*wbprodnum(11,cycle) ;

% ---- Protein from CCT units --------
% 1. Convert flow rate from ml/min -> ml per iteration (dt) 
% 2. Multiply flow rate * concentration of plasma in product
PlasmaUnit_ProteinConcentration = (1/dLtomL)*pulse_blood_expanded(cycle,2)*plasprodnum(8,cycle) ;
Protein_frm_plas_in_Plasma_unit(t) =  PlasmaUnit_ProteinConcentration * dt * (1/sectomin)*FlowRate_frmPlasma_inPlasma_unit ;

RBCUnit_ProteinConcentration = (1/dLtomL)*pulse_blood_expanded(cycle,2)*rbcprodnum(6,cycle) ;
Protein_frm_plas_in_RBC_unit(t) =  RBCUnit_ProteinConcentration * dt * (1/sectomin)*FlowRate_frmPlasma_inRBC_unit ;

PLTUnit_ProteinConcentration = (1/dLtomL)*pulse_blood_expanded(cycle,2)*pltprodnum(5,cycle) ;
Protein_frm_plas_in_PLT_unit(t) =  PLTUnit_ProteinConcentration * dt * (1/sectomin)*FlowRate_frmPlasma_inPLT_unit ;

Protein_from_CCT(t) = Protein_frm_plas_in_Plasma_unit(t) + Protein_frm_plas_in_RBC_unit(t) + Protein_frm_plas_in_PLT_unit(t) ;
% ---- Protein from CCT units --------

% ---------------------------------------------------------------------
% -- Step 4: Calculate the new concentration of protein in the blood ------
% ----------------------------------------------------------------------
Cpl_onc_numerator(t) = Total_blood_protein(t) + Protein_from_wholeblood(t) + Protein_from_CCT(t) -  Protein_lost_bleeding(t) ;
% Cpl_onc_numerator(t) = Total_blood_protein(t) + Protein_from_plasma(t) + Protein_from_wholeblood(t) + Protein_from_platelets(t) -  Protein_lost_bleeding(t) ;

Cpl_body(t+1) =  (ugtog/uLtomL) * Cpl_onc_numerator(t) / Vpl(t-1) ;
% units of ug/ml * ml/N = ug/N * 1N = ug

% ASSUME: Protein slowly gets to lymph from transfusion and redistribution, not immediately
C_I_body(t+1) =  Q_ISF(t) / (V_I(t-1)* uLtomL ) ;


% ------------------------------------------------------------------------------------------------------------
% Set capillary hydrostatic pressure from Himeno algorithm to the corresponding variable in the Jamal/R script 
    Pprot_pl_art(t)= Pprot_pl_axial(t,1) ; % plasma oncotic pressure 
    Pprot_pl_vein(t)= Pprot_pl_axial(t,50) ; % plasma oncotic pressure 
    Pprot_I(t)= Pprot_I_onc(t); 
% ------------------------------------------------------------------------------------------------------------



% --------------------------------------------------------------
% --------------------------------------------------------------
% -- NFR conversion from capillary to "full body" --------------
% --------------------------------------------------------------
% --------------------------------------------------------------

    NFR(t) = NFR_body(t);

    % NFR is always subtracted!! so -->
    % Negative NFR: minus a negative NFR = overall positive NFR = fluid moving IN to of capillary
    % Positive NFR: minus a positive NFR = overall negative NFR = fluid moving OUT of capillary

    % Interstitial Fluid pressure: Equation from Himeno et al. 2015 (eq. 9'):
    % In himeno et al. this equation is described as:
    % "A nonlinear relationship is well-known between the interstitial fluid pressure and its volume
    % from experiments on living tissue (Fig. 2A)(eq. 9′) where f1 represents
    % an equation fitted to the experimental data (ref. 9)"
    % 
    % Ref. 9 is from https://www.ahajournals.org/doi/abs/10.1161/01.res.16.5.452
    % Guyton, 1965 -> which looks like change in fluid volume vs. fluid pressure (from dogs, fig 58)  
    
    % RelativeISF=V_I(t-1)/V_ISF_initial;
    % % ISF_P(t) = -3.139*exp((1-(V_I(t-1)/V_ISF_initial))/0.12) + 3.61*(V_I(t-1)/V_ISF_initial) - (5.6964) ; 
    % ISF_P(t) = -3.139*exp(1-(RelativeISF/0.12)) + 3.61*(RelativeISF) - (5.6964) ; 

    % Per Himeno paper Fig.2A, this equation only seems valid from a
    % relative ISF of 80 to 200%
    % if RelativeISF< 0.8 % 80%
    %    ISF_P(t) = -3.139*exp(1-(0.8/0.12)) + 3.61*(0.8) - (5.6964) ; 
    % elseif RelativeISF > 2 % 200%
    %    ISF_P(t) = -3.139*exp(1-(2.0/0.12)) + 3.61*(2.0) - (5.6964) ; 
    % end


% Lymph enters the blood at a rate of about 120 mL per hour. Out of this, the right lymphatic duct receives 20 mL/hour and the thoracic duct receives roughly 100 mL/hour. The rise in interstitial fluid pressure encourages lymphatic flow.
% https://byjus.com/biology/circulation-of-lymph-flow-chart/#:~:text=Lymph%20in%20Humans-,Rate%20of%20Lymph%20Circulation,receives%20roughly%20100%20mL%2Fhour.&text=The%20rise%20in%20interstitial%20fluid%20pressure%20encourages%20lymphatic%20flow.
% 120ml /60 -> 2ml/min /60 -> 0.03ml/sec  ||| 0.03 ml/sec / 500 -> 6e-5 ml/iteration

    % scaling_fact = 9.7922e-12 * 1e5 ;   % scaling factor "s" used in eq. 12 of Himeno et al 2015, originally given as ul/ms
    % ISF lymphflow: Equation from Himeno et al. 2015 (eq. 12):
    % J_lymph(t) = 0;
    % J_lymph(t) = scaling_fact * (1/ (0.06 * exp(ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5) ) ) * (1/(cap_length*10)) ; 
    % J_lymph(t) = scaling_fact * (1/ (0.06 * exp(ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5) ) ) ; 


    % if cycle > 7000
    %    J_lymph(t) = 1e4 * SecPerBeatPerCycle(cycle) * scaling_fact * (1/ (0.06 * exp(ISF_P(t)/2.16) + 0.015 * exp(ISF_P(t)/4.5) ) ) * (1/(cap_length*10)) ; 
    % end

    % scaling_fact = 9.7922e-11 ;
    % denom= 1 + 0.06 * exp(-ISF_P(t)/2.16) + 0.015 * exp(-ISF_P(t)/4.5) ;
    % J_lymph(t) = SecPerBeatPerCycle(cycle) * scaling_fact * (1/denom) * (1/(cap_length*10)) ; 
    
    % if ISF_P(t) > 2 
    %     J_lymph(t) = 22.5 * BaseLine_Jlymph ;
    % end

    % Units of J_lymph -> uL/ms/mm Himeno et al (table 2)
    % ****** Himeno uses -> the capillary of length L (0.6 mm)
    % Jamal 2015 uses capillary tissue cyclinder length 0.03 cm
    % Casey converted cap_length * 10 -> 0.3mm for cap length
    
    % for i=1:150 
    %     scatter(V_I(i),ISF_P(i)); 
    %     hold on;
    % end
    
    % average lymphflow: 14 ul per hour?
    % R script -> lymph flow is ~14ml/min
    % J in eq 16 -> μg/ms/mm -> roughly lymph is 4L per day

    % Pirkle & Gann, 1975
    % Table 1: "Control values for model variables"
    % L = total lymphatic fluid return rate; it is a function of P_I,
    % muscular activity, etc., ml/min-kg
    % L = 0.02 ml/min-kg    

    % -----------------------------------------------------------------
    % -----------------------------------------------------------------
    %% Plasma Osmoles and Plasma Volume Module
    % Calculate the osmole changes and plasma volume changes due to consumption, bleeding, transfusion
    % -----------------------------------------------------------------
    % -----------------------------------------------------------------

    Plasma_loss_rate(t) = Plasma_compartment(t-1) * BloodVolumeLossIteration + Plasma_loss_CONSUMPTION ;
    % Plasma_loss_rate(t) = Plasma_compartment(t-1) * BloodVolumeLossIteration + 0 ;
    
    % --- original ------
    % Plasma_compartment[i] = 
    % if(i>10 & i<=81) (Plasma_compartment[i-1]  + (Plasma_transfusion_rate[i]*pick_wb(i, seed_wb, pulse_blood_expanded$give_wb[(i-1)], pulse_blood_expanded$give_wb[i])[9] - Plasma_loss_rate[i]) - NFR[i] + ISF_LymphFlow) 
    % else if(i>81 & i<=240) (Plasma_compartment[i-1]  + (Plasma_transfusion_rate[i]*pick_plasma(i, seed_plasma, pulse_blood_expanded$give_plasma[(i-1)], pulse_blood_expanded$give_plasma[i])[5] - Plasma_loss_rate[i]) - NFR[i] + ISF_LymphFlow) else (Plasma_compartment[i-1]  + (Plasma_transfusion_rate[i]*0 - Plasma_loss_rate[i]) - NFR[i] + ISF_LymphFlow)
    % --- original ------

    % Whole blood and Plasma blood products have a "dilution" term
    % Calculate if Blood product given and multiply the transfusion rate by the dilution term
    Plasma_dilution_CCT = pulse_blood_expanded(cycle,2)*plasprodnum(6,cycle) ;
    Plasma_dilution_WB = pulse_blood_expanded(cycle,4)*wbprodnum(10,cycle) ; 
    
    Plasma_compartment(t) = (Plasma_compartment(t-1)  + ( Plasma_transfusion_rate_dt(t) - Plasma_loss_rate(t)) - NFR(t) + J_lymph(t)) ;

    % tmp -------
    transfusion_check(t) = Plasma_transfusion_rate_dt(t);
    loss_check(t)         = Plasma_loss_rate(t);
    NFR_check(t)           = NFR(t);
    lymph_check(t)          = J_lymph(t);
    % --------------



    % dextrose monohydrate = 180 MW
    % 80 mg/dl = concentration of glucose in fasting state
    if (cycle > 2 && Plasma_Dextrose_Osmoles_avg(cycle-1)/Vpl_avg(cycle-1) > 80/100/198) 
              % Jansen's original ------------
              % Plasma_Dextrose_Osmoles_Metabolized(t) = (Plasma_Dextrose_Osmoles(t-1)- Plasma_Dextrose_Osmoles(t-1)*exp(-0.045)) ;
              % Jansen's original ------------

    % exp(-0.045) = 0.956 -> 
    % exp(x * 59) = 0.956 -> x*59 = -0.045 -> x = 0.00076271
    % TO CHECK MATH::::::
    %    z(1:60)=1
    % for i=2:60
    %    z(i) = z(i-1)*exp(-0.00076271)
    % end
    % y(1:2)=1
    % y(2) = y(1)*exp(-0.045)

    % Plasma_Dextrose_Osmoles_Metabolized(t) = (Plasma_Dextrose_Osmoles_avg(cycle-1)- Plasma_Dextrose_Osmoles_avg(cycle-1)*exp(decay_factor_045)) ;
    % This gives the amount of osmoles metabolized a second -> but now i
    % have to convert it to the amount of osmoles metabolized an iteration "dt"

    Plasma_Dextrose_Osmoles_Metabolized(t) = dt*Plasma_Dextrose_Osmoles_avg(cycle-1)*(decay_factor_045) ;
    
    else 
       Plasma_Dextrose_Osmoles_Metabolized(t) = 0;
    end

    % Osmolarity calculations
    Plasma_Dextrose_Osmoles(t) = Plasma_Dextrose_Osmoles(t-1) + CPD_rate_calculator_infused_dt(t)*CPD_Dextrose_Osmoles + AS_rate_calculator_infused_dt(t)*AS_Dextrose_Osmoles - Plasma_Dextrose_Osmoles_Metabolized(t) - Vpl(t-1) * BloodVolumeLossIteration *(Plasma_Dextrose_Osmoles(t-1)/Vpl(t-1)) ;
    Osmoles_difference(t) = Plasma_Osmoles(t-1) - ECF_Osmolarity(t-1)*Vpl(t-1) ;
    Osmoles_change(t) = Osmoles_difference(t) ;

    % ----------------------------------------------------------------------------------
    % ----------------------------------------------------------------------------------
    % --------- Split Plasma_Osmoles into multiple steps for readability -------------
    % ----------------------------------------------------------------------------------
    % ----------------------------------------------------------------------------------

    % Rscript: Plasma_Osmoles[i] <- Plasma_Osmoles[i-1] + Osmolarity[1]*Plasma_transfusion_rate[i] + CPD_Osmolarity*CPD_rate_calculator_infused[i] + AS_Osmolarity*AS_rate_calculator_infused[i] + 286.44*Crystalloid_rate_calculator[i]/1000 - Bleeding_rate[i-1]*(PV[i-1]/(PV[i-1]+RBCF[i-1]))*Plasma_Osmolarity[i-1] - Osmoles_change[i]*(1-exp(-0.09)) - Plasma_Dextrose_Osmoles_Metabolized[i]
    
    % -----------------
    % Step 1: Osmoles gained from transfusion
    % -----------------
    Plasma_Osmoles(t) = Plasma_Osmoles(t-1) + Osmolarity_initial*Plasma_transfusion_rate_dt(t) + CPD_Osmolarity*CPD_rate_calculator_infused_dt(t) ;
    Plasma_Osmoles(t) = Plasma_Osmoles(t) + AS_Osmolarity*AS_rate_calculator_infused_dt(t) ;
    Plasma_Osmoles(t) = Plasma_Osmoles(t) + (286.44/LtomL)*Crystalloid_infusion_rate_dt(t) ; % 0.9% Normal Saline: osmolality of 286 mOsmol L^−1

    % -----------------
    % Step 2: Osmoles lost through bleeding
    % -----------------    
    % Plasma_Osmoles(t) = Plasma_Osmoles(t) - (dt*J_bleed(t-1))*(Vpl(t-1)/(Vpl(t-1)+RBCF(t-1)))*Plasma_Osmolarity(t-1) ;
     Plasma_Osmoles(t) = Plasma_Osmoles(t) - Vpl(t-1)*Plasma_Osmolarity(t-1)*BloodVolumeLossIteration ;

    % -----------------
    % Step 3: Osmoles lost through Consumption (decay_factor) & metabolism
    % ----------------- 

    % Plasma_Osmoles(t) = Plasma_Osmoles(t) - Osmoles_change(t)*(1-exp(-0.09)) - Plasma_Dextrose_Osmoles_Metabolized(t) ;
     Plasma_Osmoles(t) = Plasma_Osmoles(t) - Osmoles_change(t)*(decay_factor_09) - Plasma_Dextrose_Osmoles_Metabolized(t) ;

    
    % -----------------
    % Step 4: Osmoles transferred between Plasma/ISF (added 10/25/24)
    % ----------------- 
    Plasma_Osmoles(t) = Plasma_Osmoles(t) + J_lymph(t-1)*ISF_Osmolarity(t-1);
 

    % ------------------------------------------------
    % ------------------------------------------------
    % ------- Plasma Volume calculation ------------
    % ------------------------------------------------
    % ------------------------------------------------


    % ------------------------
    % Step 1: Account for transfused fluid
    % ------------------------
    % where J_res = ( Total_inert_fluid_transfused(t) + RBC_transfusion_rate(t) + Plasma_transfusion_rate(t) ) ;
    Vpl(t) =  Vpl(t-1) + J_res(t) ; % Fluid "in" from transfusion


    % ------------------------
    % Step 1b: Add additional volume from 3rd spacing in the lungs (see
    % code at line ~5176)
    % ------------------------
    Vpl(t) = Vpl(t) - Volume2Transfer_3rdspace;


    % ------------------------
    % Step 2: Account for blood loss
    % ------------------------
    Vpl(t) =  Vpl(t) - dt*J_bleed(t-1)*(1-Hct_dt(t-1)) ; % Fluid loss to bleeding

    % ------------------------
    % Step 3: incorporate Plasma volume change from Net Filtration (NFR) across capillary and lymphflow
    % ------------------------
    Vpl(t) = Vpl(t) - NFR(t) + J_lymph(t) ;
    % Vpl(t) = Vpl(t) - (1/100)*NFR(t) + J_lymph(t) ;

    % ------------------------
    % Step 4: accounts for solute/solvent coupling?
    % ------------------------
    % Vpl(t) =  Vpl(t) + (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(1-exp(-0.09)) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(1-exp(-0.09))  ; 
    % Vpl(t) =  Vpl(t) + (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(1-exp(decay_factor_09)) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(1-exp(decay_factor_09))  ; 
    Vpl(t) =  Vpl(t) + (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(decay_factor_09) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(decay_factor_09)  ;     

    % Step 3 and 4 can be summarized w/:
    %  Vpl(t) = Vpl(t) + PV_change(t)

    % PV_change = (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(1-exp(-0.09)) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(1-exp(-0.09)) - NFR(t) + J_lymph(t) ;
    % PV_change = (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(1-exp(decay_factor_09)) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(1-exp(decay_factor_09)) - NFR(t) + J_lymph(t) ;
    PV_change = (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(decay_factor_09) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(decay_factor_09) - NFR(t) + J_lymph(t) ;
    % PV_change = 0;
    Plasma_Osmolarity(t) = Plasma_Osmoles(t)/Vpl(t) ;


    % -----------------
    % Step 1: ISF Osmoles changed by OsmolesChange -> Osmoles_difference(t) = Plasma_Osmoles(t-1) - ECF_Osmolarity(t-1)*Vpl(t-1) 
    % ----------------- 
    % ISF_Osmoles(t) = ISF_Osmoles(t-1) + Osmoles_change(t)*(1-exp(-0.09)) ;
    ISF_Osmoles(t) = ISF_Osmoles(t-1) + Osmoles_change(t)*(decay_factor_09) ;

    % -----------------
    % Step 2: Osmoles transferred between Plasma/ISF (added 10/25/24)
    % ----------------- 
    ISF_Osmoles(t) = ISF_Osmoles(t) - J_lymph(t-1)*ISF_Osmolarity(t-1);


    % ------------------------------------------------------------
    % ------------- Interstital Volume calculation ---------------
    % ------------------------------------------------------------


    % ------------------------
    % Step 1: Account for  fluid gained from filtration into ISF and lost to lymph
    % ------------------------
    V_I(t) = V_I(t-1) + NFR(t) - J_lymph(t) ;
    % V_I(t) = V_I(t-1) - NFR(t) + J_lymph(t) ;


    % ------------------------
    % Step 1b: Add additional volume from 3rd spacing in the lungs (see
    % code at line ~5176)
    % ------------------------
    V_I(t) = V_I(t) + Volume2Transfer_3rdspace;

    
    % ------------------------
    % Step 2: accounts for solute/solvent coupling?
    % ------------------------
    % V_I(t) = V_I(t) - ( (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(1-exp(-0.09)) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(1-exp(-0.09)) ) ;
    % V_I(t) = V_I(t) - ( (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(1-exp(decay_factor_09)) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(1-exp(decay_factor_09)) ) ;
    V_I(t) = V_I(t) - ( (Plasma_Osmoles(t-1)/ECF_Osmolarity(t-1) - Vpl(t-1))*(decay_factor_09) - (Osmoles_change(t)/Plasma_Osmolarity(t-1))*(decay_factor_09) ) ;
    % summarized V_I:
    %  V_I(t) = V_I(t-1) - PV_change(t)
    ISF_Osmolarity(t) = ISF_Osmoles(t)/V_I(t) ;
   
    % incorporates PV_change2 -> PV change due to changes in osmolarity?
    PV_change2 = (Plasma_Osmoles(t)/RBCF_Osmolarity(t) - Vpl(t))*(decay_factor_09) ;

    RBCF(t) = RBCF(t) - PV_change2 ;

    RBCF_Osmolarity(t) = RBCF_Osmoles(t)/RBCF(t) ;
    Vpl(t) =  Vpl(t) + PV_change2 ;
    Plasma_Osmolarity(t) = Plasma_Osmoles(t)/Vpl(t) ;

    NRBCF_Osmoles(t) = NRBCF_Osmoles(t-1) ; % from R script
    ISF_change3 = (ISF_Osmoles(t)/NRBCF_Osmolarity(t-1) - V_I(t))*(decay_factor_09) ;
    NRBCF(t) = NRBCF(t-1) - ISF_change3 ;
    NRBCF_Osmolarity(t) = NRBCF_Osmoles(t)/NRBCF(t) ;
    V_I(t)= V_I(t)+ISF_change3;
    ISF_Osmolarity(t) = ISF_Osmoles(t)/V_I(t) ;

    ECF(t) = Vpl(t) + V_I(t) ;
    ECF_Osmoles(t) = Plasma_Osmoles(t) + ISF_Osmoles(t) ;
    ECF_Osmolarity(t) = ECF_Osmoles(t)/ECF(t) ;

    Calculated_blood_volume(t) = RBCF(t) + Vpl(t) ;

    % in R script Hb level is ~12-13
    Hb_level(t) = Hb_pool(t)/((RBCF(t)+Vpl(t))/100) ;
    % Total Volume = Volume of plasma + volume of RBC
    Hct_dt(t) = (RBCF(t)/(RBCF(t)+Vpl(t))) ;

% -----------------------------
% --- Colloid Compartment -----
% -----------------------------

% -----------------------------
% Step 1: Calculate amount of colloids lost by bleeding (Qpl_bld in Jamal script? but they use Hct instead of compartment volumes?)
% Colloid_loss_rate(t) = (dt*J_bleed(t-1))*(Colloid_compartment(t-1)/(RBCF(t-1) + Vpl(t-1))) ; 
% Colloid_loss_rate(t) = Colloid_compartment(t-1) * BloodVolumeLossIteration ; 
Colloid_loss_rate(t) = Colloid_compartment(t-1) * BloodVolumeLossIteration + Colloid_loss_CONSUMPTION; 

% -----------------------------
% Step 2: Colloids in plasma gained from infusion & lost by bleeding (equal to Qpl_inf in Jamal script)
Colloid_compartment(t) = Colloid_compartment(t) + ( Plasma_transfusion_rate_dt(t) - Colloid_loss_rate(t) ) ; 

% -----------------------------
% Step 3: Colloids in plasma lost to filtering into ISF, and gained from LymphFlow
Colloid_compartment(t) = Colloid_compartment(t) - NFR(t) + J_lymph(t) ;

% -----------------------------
% % Step 4: Calculate new colloid concentration
% % original: -------
% % Cpl(t) = (Qpl_inf(t) + Qpl_bld(t)) / (Vpl(t)/100) ; % this says bleeding only changes blood volume -> not colloid concentration, i guess ok if losing WB
% % ----------% 
% %     % I found this reference and it didn't really help, i don't know where 2.0 comes from or what it represents...
% C_I(t)=2.0*V_ISF_initial/V_I(t);    %vpl=(1-Hct)*vrbc/Hct = (1-Hct)*vtot;
%    % Pprot_I = Oncotic pressure from protein in interstitium -> units? 
%     % Jamal 2014 -> eq5 -> Derived from: Boyers, G., et al., 1972.
% Pprot_pl(t)= 0.2274*Cpl(t)^2+2.1755*Cpl(t); % plasma oncotic pressure 
% Pprot_I(t)= 0.2274*C_I(t)^2+2.1755*C_I(t); 

% -----------------------------------------
% ------- Colloid Compartment -------------
% -----------------------------------------


% -------------------------------------------------------------------------------
% -------------------------------------------------------------------------------
%% Calculate consumption parameters for INR, fibrinogen, platelets 
% -------------------------------------------------------------------------------
% -------------------------------------------------------------------------------

    Plasma_dilution_percent_dt(t) = ((Plasma_compartment(t))/(Vpl(t)))*100 ;

    % if Plasma_compartment(t) > Vpl(t)
    %     Plasma_compartment(t) = Vpl(t);
    % end

    % CV: 04/05/2025 -> 
    % Modified INR if outside of "measureable range".
    % Now if plasma compartment too large (% > 100) -> PT <10.4
    % Now if plasma compartment too small (% < 1.0) -> PT >120 7
    
    if Plasma_dilution_percent_dt(t) >= 100
        Plasma_dilution_percent_dt(t) = 100 ;
    elseif Plasma_dilution_percent_dt(t) <= 1.0
        Plasma_dilution_percent_dt(t) = 1.0 ;    
    end

    % ------------------------------------------
    % PT_dilution_curve_dt(t) = interp1(PT.Plasma_dilution_percent, PT.PT_dilution_curve, Plasma_dilution_percent_dt(t), "linear") ;    
    PT_dilution_curve_dt(t) = Grid_PT(Plasma_dilution_percent_dt(t)); % Gridded Interpolation ~10x faster in Matlab for repeated calculations
    % PT_dilution_curve_dt(t) = dt * PT_dilution_curve(cycle) ;
    % --------------------------------------

    INR(t) = (PT_dilution_curve_dt(t)/10.8)^1.07 ;

    % Plasma_transfusion_rate = ml/iteration (converted from ml/min) * wbprodnum (should be ~mg/mL -> ~3.11)
    Fibrin_WB   = Plasma_transfusion_rate_dt(t) * wbprodnum(6,cycle);
    Fibrin_CCT  = Plasma_transfusion_rate_dt(t) * plasprodnum(3,cycle);
    Fibrinogen_gain_dt(t) = Fibrin_WB + Fibrin_CCT;

    Fibrinogen_loss(t) = Fibrinogen_pool(t-1)*BloodVolumeLossIteration + Fibrinogen_loss_CONSUMPTION ;

    Fibrinogen_pool(t) = Fibrinogen_pool(t-1) + Fibrinogen_gain_dt(t) - Fibrinogen_loss(t) ;
    Fibrinogen_dilution_volume(t) = Vpl(t) ;
    Fibrinogen_level(t) = Fibrinogen_pool(t)/Fibrinogen_dilution_volume(t) ;

    % Platelets_gain = ml/iteration (converted from ml/min) * wbprodnum (should be ~mg/mL -> ~3.11)
    Platelets_gain(t) = Platelet_transfusion_rate_dt(t) ;


    Platelets_loss(t) = Platelets_pool(t-1)*BloodVolumeLossIteration + Platelet_loss_CONSUMPTION;
    % Platelets_loss(t) = Platelets_pool(t-1)*BloodVolumeLossIteration;

    Platelets_pool(t) = Platelets_pool(t-1) + (Platelets_gain(t) - Platelets_loss(t)) ;
   
    Uncorrected_platelets_count(t) = (Platelets_pool(t)/(RBCF(t)+Vpl(t)))/10^3 ;    
    % Moved adjusted platlet and percent platelet count to be a monitor variable -> I need the
    % dt average of Uncorrected_platelets_count for interpolation
    % I could consider moving back...

    Percent_calculated_platelets = (Uncorrected_platelets_count(t)/230000)*100 ; % in percentage
    %Percent_calculated_platelets_avg(cycle_m) = sum(Percent_calculated_platelets(1:N)) /N ;

    % Adjusted_platelet_count(t) = 230000*(interp1(Platelets.Percent_calculated_platelets,Platelets.Platelets_adjustment_factor, Percent_calculated_platelets, "linear")/100) ;
    Adjusted_platelet_count(t) = 230000*Grid_plts(Percent_calculated_platelets)/100 ;

    % CV: 04/05/2025 -> 
    % Modified platlet count outside of "measureable range".
    % Now if plt too large (% > 500) -> plt = 230
    % Now if plt too small (% <0) -> plt = 7
    
    % OLD IMPLEMENTATION IN CV SCRIPT
    % if isnan(Adjusted_platelet_count(t)) 
    %     Adjusted_platelet_count(t) = 230000 ;
    % end
    
    if isnan(Adjusted_platelet_count(t))
        if Percent_calculated_platelets > 500
            Adjusted_platelet_count(t) = 230000 ;
        elseif Percent_calculated_platelets < 0
            Adjusted_platelet_count(t) = 5000 ;    
        end
    end


% End of Calcaulate consumption parameters: INR, fibrinogen, etc. -----------------

% ---------------------------------------------------------------
% ---------------------------------------------------------------
% ------- End of Integrated Fluid Balance Module ----------------
% ---------------------------------------------------------------
% ---------------------------------------------------------------

% end_fluidbalance_module(cycle) = toc ;

% ---------------------------------------------------------------
% ---------------------------------------------------------------
%% Run the Tissue Oxygenation module (O2 module)
% ---------------------------------------------------------------
% ---------------------------------------------------------------
% # 1st: calculate consumption with Michaelis Mentin eq.
% # 2nd: calculate flow of blood into next capillary segment 
% # 3rd: Calculate Capillary O2 concentration pressure
% # 4th: Calculate Capillary O2 concentration
% # 5th: Calculate SaO2 and capillary O2 pressure
% # 6th: Calculate O2 gradient from capillary to tissue bundle
% # 7th: Calculate O2 concentration along axial unit (flow from previous, and flow away towards next seg.)
% # 8th: Calculate admittance matrix (cap_g_interface module) for tissue bundle
% # 9th: Calculate O2 matrix for tissue bundle

K_t_tot_dt(t)=(1.21-4.3*Hct_dt(t)+23.6*(Hct_dt(t))^2)*1e-6; %4.4e-6 %original;
% g_cap=g_cap_tot(cycle_m)*2*pi*r_capillary*axial_res; %4.4e-6*2*pi*r_capillary*axial_res;%original
part_one = K_t_tot_dt(t) * 2*pi*r_capillary(cycle) ;
mass_transfer_coeff_OneCapSeg = part_one * axial_res ;
g_d_u(1:capillary_segments) = mass_transfer_coeff_OneCapSeg ;    


% --------------------------------------------------------------------
% CHANGE LOG (date): O2 module fully reworked. The oxy-hemoglobin
% dissociation relation (SaO2_pred), previously approximated by refitting
% a 9th-order polynomial (Jamal 2015) to the Adair equation every cycle, was replaced
% with the exact closed-form Adair equation, computed once before the
% simulation (the Adair coefficients are fixed physiological constants
% and were confirmed to never change during the run, making per-cycle
% refitting both unnecessary and a source of error). This eliminates a
% fitting-ceiling bug where the polynomial topped out at 0.9991 instead
% of approaching 1.0, causing fzero to fail whenever a target SaO2 value
% exceeded that ceiling, and removes the risk of polynomial extrapolation
% blowup outside the original fitted domain. Boundary condition lookups
% (Adair_table(round(...))) were replaced with direct SaO2_pred(...) evaluation
% to avoid integer-rounding error. Separately, both the pulmonary and
% tissue capillary axial O2 concentration updates were converted from
% explicit to implicit (backward Euler) schemes, following the same
% approach already applied to the pulmonary tissue PO2 diffusion update,
% removing CFL-type instability under high blood flow. Together these
% changes resolved a recurring fzero failure that appeared stochastically
% across simulated patients at varying cycles.
% --------------------------------------------------------------------

if cycle >= equilibrationA && O2_module == 1
    
    if mod(cycle,O2ModuleFrequency) == 0    
    % ============================================================
    % O2 MODULE SUBSTEPPING
    % ============================================================
    % start_O2_consumption_module(cycle) = toc ;
    Nsub = 4;
    dt_o2 = dt/Nsub;
    
    Qb_dt(t)=Qbnch_out(2,t)/(1.2e9);

    % ------------------------------------------------------------
    % Initialize O2 substep states from the beginning of this
    % outer O2 timestep
    % ------------------------------------------------------------
    tissue_pO2_sub = tissue_pO2(1:t_elem,t-1);
    Cap_O2_conc_sub = Cap_O2_conc(1:capillary_segments,t-1);

    pulm_PO2_sub = pulm_PO2(1:pulm_t_elem,t-1);
    pulm_Cap_O2_conc_sub = pulm_Cap_O2_conc(1:pulm_capillary_segments,t-1);

    Y_Cdt_sub(:,:) = AdmittanceMatrix_d3( ...
        r_capillary, axial_res, ...
        t_elem, capillary_segments, tissue_layers,...
        Y, [], ...
        g_L_R, g_d_u, Cijt_tissue_capacitance, ...
        secperbeat, dt_o2) ;

    pulm_Y_Cdt_sub = AdmittanceMatrix_d3( ...
        pulm_r_capillary, pulm_axial_res, ...
        pulm_t_elem, pulm_capillary_segments, pulm_tissue_layers, ...
        pulm_Y, [], ...
        pulm_g_L_R, pulm_g_d_u, pulm_Cijt_tissue_capacitance, ...
        secperbeat, dt_o2);  

    % ============================================================
    % SUBSTEP LOOP
    % ============================================================

    for isub = 1:Nsub

    % ========================================================
    %                 TISSUE / SYSTEMIC CIRCUIT
    % ========================================================

    % --------------------------------------------------------
    % Step 1: Oxygen consumption
    % --------------------------------------------------------
    part_one   = Km + tissue_pO2_sub;
    part_two   = tissue_pO2_sub ./ part_one;
    part_three = M_elem(1:t_elem)' .* part_two;
    PO2_consmp_sub = max(part_three,0);

    % --------------------------------------------------------
    % Step 2: Capillary O2 transport
    % --------------------------------------------------------
    O2_conc_CapFlow_perUnitVol = Qb_dt(t) * dt_o2 / c_seg_vol;

    % --------------------------------------------------------
    % Capillary pressure/concentration transfer coefficient
    % --------------------------------------------------------    
    Cap_O2_conct_pres = (2/r_capillary(cycle)) * dt_o2 * K_t_tot_dt(t);   

    % --------------------------------------------------------
    % Arterial boundary condition — exact Adair eval, no rounding
    % --------------------------------------------------------
    Cap_O2_conc_sub(1) = alpha_c * Arterial_PO2(cycle) + Hct_dt(t) * (MCHC(cycle-1)/100) * O2_Hb * SaO2_pred(Arterial_PO2(cycle));

    % --------------------------------------------------------
    % Convert capillary O2 concentration to PO2
    % --------------------------------------------------------
    % SaO2_sub      = zeros(capillary_segments,1);
    % cap_press_sub = zeros(capillary_segments,1);
    % 
    % for x = 1:capillary_segments
    %     SaO2_sub(x) = (Cap_O2_conc_sub(x) - alpha_c * Arterial_PO2(cycle)) / (Hct_dt(t) * (MCHC(cycle-1)/100) * O2_Hb);
    %     SaO2_clamped = min(max(SaO2_sub(x), 0), S_max_fit_150);
    %     cap_press_sub(x) = fzero(@(pO2) SaO2_pred(pO2) - SaO2_clamped,[0 S_max_fit_150]);
    % end

    % --------------------------------------------------------
    % Convert capillary O2 concentration to PO2 — CONTENT INVERSION
    % --------------------------------------------------------
    SaO2_denom = Hct_dt(t) * (MCHC(cycle-1)/100) * O2_Hb;
    O2_content_tbl = alpha_c * pO2_grid_content + SaO2_denom * SaO2_pred_grid;   % monotonic, rebuilt each substep since Hb_cap varies

    Cap_O2_conc_clamped = min(max(Cap_O2_conc_sub(1:capillary_segments), O2_content_tbl(1)), O2_content_tbl(end));
    cap_press_sub = interp1(O2_content_tbl, pO2_grid_content, Cap_O2_conc_clamped, 'linear');

    % (SaO2_sub is no longer needed as an intermediate — but if you still want
    % it for logging/plotting, recover it directly:)
    SaO2_sub = SaO2_pred(cap_press_sub);

    % --------------------------------------------------------
    % Capillary -> tissue PO2 gradient
    % --------------------------------------------------------
    Cap_O2_conct_gradient_sub = zeros(capillary_segments,1);
    Cap_O2_conct_gradient_sub(2:capillary_segments) = cap_press_sub(2:capillary_segments) - tissue_pO2_sub(2:capillary_segments);

    % --------------------------------------------------------
    % Axial capillary transport — IMPLICIT (matches pulmonary fix below)
    % --------------------------------------------------------
    C_old = Cap_O2_conc_sub;
    C_new = zeros(capillary_segments,1);
    C_new(1) = C_old(1);
    alpha_tis = O2_conc_CapFlow_perUnitVol;
    beta_tis  = Cap_O2_conct_pres;
    for i = 2:capillary_segments
        C_new(i) = ( C_old(i) - beta_tis*Cap_O2_conct_gradient_sub(i) + 2*alpha_tis*C_new(i-1) ) / (1 + 2*alpha_tis);
    end
    Cap_O2_conc_sub = C_new;

    % --------------------------------------------------------
    % Step 3: Tissue/capillary admittance
    % --------------------------------------------------------    
    inv_t_cap = 1 ./ Cijt_tissue_capacitance(:);    
    inv_t_cap_dt = inv_t_cap * dt_o2; 
    multip_sub = zeros(t_elem,1);
    multip_sub(1:capillary_segments) = g_d_u(1) .* cap_press_sub;  

    % --------------------------------------------------------
    % Tissue PO2 update
    % --------------------------------------------------------    
    tissue_pO2_sub = tissue_pO2_sub - Y_Cdt_sub(1:t_elem,1:t_elem) * tissue_pO2_sub ...
        - PO2_consmp_sub .* inv_t_cap_dt + multip_sub .* inv_t_cap_dt;

    % ========================================================
    % PULMONARY CIRCUIT
    % ========================================================   
    pulm_r_capillary(cycle) = r_capillary(cycle);    
    pulm_K_t_tot_dt(t) = (1.21 - 4.3*Hct_dt(t) + 23.6*(Hct_dt(t))^2) * 1e-6;    
    part_one = pulm_K_t_tot_dt(t) * 2*pi*r_capillary(cycle-1);    
    pulm_mass_transfer_coeff_OneCapSeg = part_one * axial_res;    
    pulm_g_d_u(1:pulm_capillary_segments) = pulm_mass_transfer_coeff_OneCapSeg;    
    pulm_g_d_u(pulm_capillary_segments+1:pulm_t_elem) = g_d_u(pulm_capillary_segments+1:pulm_t_elem);
    
    % --------------------------------------------------------
    % Pulmonary capillary flow
    % --------------------------------------------------------    
    pulm_O2_conc_CapFlow_perUnitVol = Qb_dt(t) * dt_o2 / c_seg_vol;    
    pulm_Cap_O2_conct_pres = (2/pulm_r_capillary(cycle)) * dt_o2 * pulm_K_t_tot_dt(t);
    
    % --------------------------------------------------------
    % Venous boundary condition — exact Adair eval, no rounding
    % --------------------------------------------------------    
    pulm_Cap_O2_conc_sub(1) = alpha_c * Venous_PO2(cycle) + Hct_dt(t) * (MCHC(cycle-1)/100) * O2_Hb * SaO2_pred(Venous_PO2(cycle));
    
    % --------------------------------------------------------
    % Pulmonary capillary PO2
    % --------------------------------------------------------    
    % pulm_SaO2_sub = zeros(pulm_capillary_segments,1);
    % pulm_cap_press_sub = zeros(pulm_capillary_segments,1);
    % 
    % for x = 1:pulm_capillary_segments    
    %     pulm_SaO2_sub(x) = (pulm_Cap_O2_conc_sub(x) - alpha_c * Venous_PO2(cycle)) / (Hct_dt(t) * (MCHC(cycle-1)/100) * O2_Hb);            
    %     pulm_SaO2_clamp = min(max(pulm_SaO2_sub(x), 0), S_max_fit_150);
    %     pulm_cap_press_sub(x) = fzero(@(pO2) SaO2_pred(pO2) - pulm_SaO2_clamp, [0 S_max_fit_150]);    
    % end
    
    % --------------------------------------------------------
    % Pulmonary capillary PO2 — CONTENT INVERSION
    % --------------------------------------------------------
    pulm_Cap_O2_conc_clamped = min(max(pulm_Cap_O2_conc_sub(1:pulm_capillary_segments), O2_content_tbl(1)), O2_content_tbl(end));
    pulm_cap_press_sub = interp1(O2_content_tbl, pO2_grid_content, pulm_Cap_O2_conc_clamped, 'linear');

    pulm_SaO2_sub = SaO2_pred(pulm_cap_press_sub);

    % --------------------------------------------------------
    % Pulmonary capillary -> tissue PO2 gradient
    % --------------------------------------------------------    
    pulm_Cap_O2_conct_gradient_sub = zeros(pulm_capillary_segments,1);    
    pulm_Cap_O2_conct_gradient_sub(:) = pulm_cap_press_sub(:) - reshape(pulm_PO2_sub(1:pulm_capillary_segments), pulm_capillary_segments, 1);

    % --------------------------------------------------------
    % Update pulmonary capillary O2 concentration — IMPLICIT
    % --------------------------------------------------------
    alpha_pulm = pulm_O2_conc_CapFlow_perUnitVol;
    beta_pulm  = pulm_Cap_O2_conct_pres;

    C_old_p = pulm_Cap_O2_conc_sub;
    C_new_p = zeros(pulm_capillary_segments,1);
    C_new_p(1) = C_old_p(1);

    for i = 2:pulm_capillary_segments
        C_new_p(i) = ( C_old_p(i) - beta_pulm*pulm_Cap_O2_conct_gradient_sub(i) + 2*alpha_pulm*C_new_p(i-1) ) / (1 + 2*alpha_pulm);
    end

    pulm_Cap_O2_conc_sub = C_new_p;

        % ========================================================
        % END OF ONE O2 SUBSTEP
        % ========================================================
    end % for isub = 1:Nsub

    % --------------------------------------------------------
    % Pulmonary admittance matrix / tissue PO2 — IMPLICIT, once per cycle
    % --------------------------------------------------------    
    pulm_inv_t_cap = 1 ./ pulm_Cijt_tissue_capacitance';    
    pulm_inv_t_cap_dt = pulm_inv_t_cap * dt_o2;    
    pulm_multip_sub = zeros(pulm_t_elem,1); 
    pulm_multip_sub(1:pulm_capillary_segments) = pulm_g_d_u(1) .* pulm_cap_press_sub;

    I_mat = eye(pulm_t_elem);
    A_sys = I_mat + pulm_Y_Cdt_sub(1:pulm_t_elem,1:pulm_t_elem);
    source_terms = pulm_PO2_sub - pulm_PO2_consmp_sub .* pulm_inv_t_cap_dt + pulm_multip_sub .* pulm_inv_t_cap_dt;

    AlveolarAtmosphereRadialShell = pulm_t_elem - pulm_capillary_segments;
    boundary_idx = AlveolarAtmosphereRadialShell:pulm_t_elem;

    A_sys(boundary_idx, :) = 0;
    A_sys(sub2ind(size(A_sys), boundary_idx, boundary_idx)) = 1;
    source_terms(boundary_idx) = 104;

    pulm_PO2_sub = A_sys \ source_terms;

    % ============================================================
    % COPY FINAL SUBSTEP STATE BACK TO MAIN ARRAYS
    % ============================================================
    tissue_pO2(1:t_elem,t) = tissue_pO2_sub;
    Cap_O2_conc(1:capillary_segments,t) = Cap_O2_conc_sub;
    cap_press(1:capillary_segments,t) = cap_press_sub;
    SaO2(1:capillary_segments,t) = SaO2_sub;
    PO2_consmp(1:t_elem,t) = PO2_consmp_sub;

    pulm_PO2(1:pulm_t_elem,t) = pulm_PO2_sub;
    pulm_Cap_O2_conc(1:pulm_capillary_segments,t) = pulm_Cap_O2_conc_sub;
    pulm_cap_press(1:pulm_capillary_segments,t) = pulm_cap_press_sub;
    pulm_SaO2(1:pulm_capillary_segments,t) = pulm_SaO2_sub;
    pulm_PO2_consmp(1:pulm_t_elem,t) = pulm_PO2_consmp_sub;

% ============================================================
% Continue with your rest of  code
% ============================================================


    % ----------------------------------------------------
    % ----------------------------------------------------
    % "consumption_Hct.m" module is finished
    % returning to module "compute_with_consumption"
    % ----------------------------------------------------
    % ----------------------------------------------------

    
    % ---- original ----
    % consumption_Hct;
    % PO2_avg(t) =  sum(PO2(1:t_elem)/t_elem );
    % PO2_cons_avg(t) = sum(PO2_consmp(1:t_elem)/t_elem);
    % P_EC(t)=cap_press(c_elem);
    % 
    % PO2_cell_sum(t)=sum(PO2(1:t_elem))/t_elem;
    % 
    % for i = 1:tissue_layers
    %    PO2_capdir_avg(t,i)=(sum(PO2((i-1)*c_elem+1:i*c_elem))/c_elem);
    % end
    % 
    % P_EC(t)=cap_press(c_elem);
    % ---- original -------


    % -------------------------------------------------------
    % ---- Tissue Cylinder Average per iteration dt ---------
    % -------------------------------------------------------
    % At each iteration, "dt", calculate the average value of PO2,
    % consumption, etc. across all "t_elem" of the total tissue cylinder
    PO2_avg(t) =  sum(tissue_pO2(1:t_elem,t))/t_elem ;
    PO2_consumption_avg(t) = sum(PO2_consmp(1:t_elem,t))/t_elem; 
    PO2_minimum_avg(t) = min(tissue_pO2(1:t_elem,t)) ;
    cap_press_VenousEnd(t)=cap_press(capillary_segments,t);
    % Jamal script -> P_EC variable changed to "cap_press_VenousEnd"
    % CV: I think P_EC stands for the capillary pressure or "Voltage"
    % across the capillary. I think its P_ "exit capillary"??? but variable name is confusing and non-descriptive
    
    PO2_cell_sum(t)=sum(tissue_pO2(1:t_elem, t))/t_elem;    
    for i = 1:tissue_layers
        PO2_capdir_avg(t,i)=(sum(tissue_pO2((i-1)*capillary_segments+1:i*capillary_segments,t))/capillary_segments);
    end
    
    % ---- Alveolar Module ---------
    pulm_PO2_dt_avg(t) =  sum(pulm_PO2(1:pulm_t_elem,t))/pulm_t_elem ;
    pulm_PO2_minimum_dt(t) = min(pulm_PO2(1:pulm_t_elem,t)) ;
    pulm_PO2_consumption_dt_avg(t) = sum(PO2_consmp(1:pulm_t_elem,t))/pulm_t_elem;
    pulm_cap_press_ArterialEnd = cap_press(pulm_capillary_segments,t);
    pulm_PO2_cell_sum(t)=sum(pulm_PO2(1:pulm_t_elem,t))/pulm_t_elem;

    for i = 1:pulm_tissue_layers
        pulm_PO2_capdir_avg(t,i)=(sum(pulm_PO2((i-1)*pulm_capillary_segments+1:i*pulm_capillary_segments,t))/pulm_capillary_segments);
    end

    % ------------------------------------------------------------
    % ------------------------------------------------------------
    % --- Save "Cycle Average" Values  ------
    % ------------------------------------------------------------
    % ------------------------------------------------------------

    % ------------------------------------------------------------
    % --- Plot O2 Module curves at specific cycles ------
    % ------------------------------------------------------------

    % Save Key O2 Variables at defined time points
    % save 1 minute of heart cycles
    if (cycle == phaseOne-O2ModuleFrequency && t ==N) || ...
       (cycle == phaseTwo-O2ModuleFrequency && t ==N) || ...
       (cycle == phaseThree-O2ModuleFrequency && t ==N) || ...
       (cycle == phaseFour-O2ModuleFrequency && t ==N) || ...
       (cycle == surgical_hemostasis+O2ModuleFrequency && t ==N) || ...
       (cycle == phaseFive+O2ModuleFrequency && t ==N)
        
        O2_mod_time_index = O2_mod_time_index + 1;
        tissue_Cylinder_O2(1:t_elem,O2_mod_time_index)=tissue_pO2(1:t_elem,N);
        tissue_capillary_O2(1:capillary_segments,O2_mod_time_index)=cap_press(1:capillary_segments,N);
        tissue_o2_consumption(1:t_elem,O2_mod_time_index)=PO2_consmp(1:t_elem,N);

        alveolar_cylinder_O2(1:pulm_t_elem,O2_mod_time_index)=pulm_PO2(1:pulm_t_elem,N);
        alveolar_capillary_O2(1:pulm_capillary_segments,O2_mod_time_index)=pulm_cap_press(1:pulm_capillary_segments,N);
        alveolar_o2_consumption(1:pulm_t_elem,O2_mod_time_index)=pulm_PO2_consmp(1:pulm_t_elem,N);

        tissue_O2_extraction_keytimepoints(cycle) = tissue_capillary_O2(1,O2_mod_time_index) - tissue_capillary_O2(capillary_segments,O2_mod_time_index) ;
    end

    % ------------------------------------------------------------
    % --- Plot O2 Module curves at specific cycles ------
    % ------------------------------------------------------------

    % The O2 module takes N iterations to "equilibrate" and give an output for oxygenation at a specific cycle
    % Now After running the O2 module we need to save the final PO2 or
    % capillary pressure and record this value for a specific cycle. 
    % To save computational time, only run this step at the final iteration
    % of the oxygenation cycle (iteration when t=N)
    if t == N
        % ----------------------------------------------------------------
        % First define the Venous pO2 and the Arterial pO2 which will be
        % used for the boundary conditions of next run of Oxygenation module
        Venous_PO2(cycle+1:cycle+O2ModuleFrequency) = cap_press(capillary_segments,N) ;
        Arterial_PO2(cycle+1:cycle+O2ModuleFrequency) = pulm_cap_press(capillary_segments,N) ;
        % ----------------------------------------------------------------
        
        % ------------------------------------------------
        % Calc Miscellaneous Values that might be useful?
        tissue_O2_extraction(cycle+1:cycle+O2ModuleFrequency) = cap_press(1,N) - cap_press(capillary_segments,N);
                       
        % computation of segment volume
        for j = 1: tissue_layers
            tmp_array=1+capillary_segments*(j-1): j*capillary_segments;
            PO2_shell_avg_perVol(cycle,j) = sum(tissue_pO2(tmp_array,N)) / t_seg_vol(j*capillary_segments) ;
        end
        % ------------------------------------------------
        
        % ---- Tissue Cylinder ---------
        PO2_avg_plot(cycle:cycle+O2ModuleFrequency) = sum(PO2_avg(1:N)) / N ; % O2 module run 1x/60cycles
        PO2_FinalShellavg_plot(cycle:cycle+O2ModuleFrequency) = sum(tissue_pO2(t_elem-capillary_segments:t_elem,N)) / capillary_segments ; % O2 module run 1x/60cycles
        PO2_cycleAvg_plot(cycle:cycle+O2ModuleFrequency) = sum(tissue_pO2(1:t_elem,N))/t_elem ;
        PO2_cycle_minimum(cycle:cycle+O2ModuleFrequency) = min(tissue_pO2(1:t_elem,N)) ;
        
        % Consumption is averaged over the last 50 iterations to smooth the
        % surface curve as opposed to just the N'th iteration
        PO2_consumption_cycle(cycle:cycle+O2ModuleFrequency) = sum (sum(PO2_consmp( 1:t_elem,(N-50:N) )) )/t_elem;
        
        % Now translate the consumption of the tissue around the capillary
        % into an approximation of the "total bodies" O2 consumption
        PO2_consumption_body(cycle:cycle+O2ModuleFrequency) = sectomin * numberofCapillaries * PO2_consumption_cycle(cycle:cycle+O2ModuleFrequency);
        
        % Calculate the average O2 pressure along the axial length of the
        % Capillary at the N'th iteration
        CapPress_Avg_cycle(cycle:cycle+O2ModuleFrequency) = sum(cap_press(1:capillary_segments,N)) / capillary_segments;
        % Calculate the average O2 saturation along the axial length of the
        % Capillary at the N'th iteration       
        SaO2_avg_Cycle(cycle:cycle+O2ModuleFrequency)=sum(SaO2(1:capillary_segments,N))/capillary_segments ;
        
        % ---- Alveolus/Alveolar Cylinder ---------
        pulm_PO2_avg_plot(cycle:cycle+O2ModuleFrequency) = sum(pulm_PO2(1:N)) / N ; % O2 module run 1x/60cycles
        pulm_PO2_FinalShellavg_plot(cycle:cycle+O2ModuleFrequency) = sum(pulm_PO2(pulm_t_elem-pulm_capillary_segments:pulm_t_elem,N)) / pulm_capillary_segments ; % Should Be constant value that we set
        % pulm_PO2_consmp_cycle(cycle:cycle+O2ModuleFrequency) = sum(pulm_PO2_consmp(1:pulm_capillary_segments,N)) / pulm_capillary_segments;
        pulm_PO2_consmp_cycle(cycle:cycle+O2ModuleFrequency) = sum(sum(pulm_PO2_consmp( 1:pulm_t_elem,(N-50:N) )) )/pulm_t_elem;
        
        pulm_CapPress_Avg_cycle(cycle:cycle+O2ModuleFrequency) = sum(pulm_cap_press(1:pulm_capillary_segments,N)) / pulm_capillary_segments;
        pulm_SaO2_avg_Cycle(cycle:cycle+O2ModuleFrequency)=sum(pulm_SaO2(1:pulm_capillary_segments,N))/pulm_capillary_segments ;

        % ----- Set the "tissue O2" for next iterations t=2 to be this cycles N ----- 
        tissue_pO2(1:t_elem,1) = tissue_pO2(1:t_elem,N) ;
        tissue_pO2(1:t_elem,2:N) = 0 ;
        pulm_PO2(1:pulm_t_elem,1) = pulm_PO2(1:pulm_t_elem,N);
        pulm_PO2(1:pulm_t_elem,2:N) = 0;
        % -----------------------------------------------------------------------------------
        
        % ----- Set the "Capillary O2 pressure" for next iterations t=2 to be this cycles N ----- 
        cap_press(1:capillary_segments,1) = cap_press(1:capillary_segments,N);
        cap_press(1:capillary_segments,2:N) = 0;
        pulm_cap_press(1:pulm_capillary_segments,1) = pulm_cap_press(1:pulm_capillary_segments,N) ;
        pulm_cap_press(1:pulm_capillary_segments,2:N) = 0 ;
        % -----------------------------------------------------------------------------------
        
        % ----- Set the concentrations of Oxygen for next iterations t=2 to be this cycles N ----- 
        Cap_O2_conc(1:capillary_segments,1) = Cap_O2_conc(1:capillary_segments,N) ; 
        Cap_O2_conc(1:capillary_segments,2) = Cap_O2_conc(1:capillary_segments,1) ; 
        Cap_O2_conc(1:capillary_segments,3:N+1) = 0;
        pulm_Cap_O2_conc(1:pulm_capillary_segments,1) = pulm_Cap_O2_conc(1:pulm_capillary_segments,N) ;
        pulm_Cap_O2_conc(1:capillary_segments,2) = pulm_Cap_O2_conc(1:capillary_segments,1) ; 
        pulm_Cap_O2_conc(1:pulm_capillary_segments,3:N+1) = 0 ;
        % ------------------------------------------------------------------------------------------
        
    end % End of if t==N ( to set the starting value for next iteration of module)

    % ------------------------------------------------------------
    % --- End of Save "Cycle Average" Values  ------
    % ------------------------------------------------------------

    end %end of if mod(cycle,O2moduleFrequency)==0
end % end of if >equilibrationA and O2module==1

% end_consumption_module2(cycle) = toc ;


% ---------------------------------------------------------------
% ---------------------------------------------------------------
% ---- Deleted/reorganized the monitor_variables1(t).m module
% ---------------------------------------------------------------
% ---------------------------------------------------------------

% record the flow/pressure/volume at each time step -> done before
% reinitializing the vector for "dt" = 2

end % end for loop t = 2:N

% end_t2N_loop(cycle) = toc ;


% ----------------------------------------------------------------------
% ------- Uncomment to Save the values of each variable at each ----------
% ------- iteration of t for each cycle -----------------------------------
% ----------------------------------------------------------------------

% Moved all "Over time" variables to a separate module ----
% **** Uncomment if you want to save all "over time" variables ****
OneCycle = 1:N;
NextCycle = (cycle-1)*N + (1:N);
% OvertimeVariables = Module_RecordVariablesOverTime(...
%     OvertimeVariables,...
%     N, OneCycle, NextCycle, N_pulm, N_branch, ...
%     Left_Ventricle, Right_Ventricle, Left_Atrium, Right_Atrium, ...
%     Vbnch, Vseg, Vvein, Vpulm, ...
%     Pbnch, Pseg, Pvein, Ppulm, Ppulm_out,  ...
%     Qbnch_inp, Qbnch_out, Qseg, Qvein, Qpulm, ...
%     Ra, La, Enor_cycle, tn, ...
%     Pdia, P_systole, P_chamber, ...
%     R_brnch_art, R_brnch_vein, R_pulm, R_systemic_vein, R_heart, ...
%     Pprot_pl, Pprot_I, Plasma_compartment, Plasma_loss_rate, ...
%     J_bleed, J_res, ...
%     MCHC_over_time, Hb_level, Hb_gain_dt, Hb_loss, Hb_pool, ...
%     Vpl, V_I, ISF_change3, ThirdSpacing_Vol, Plasma_dilution_percent_dt, ...
%     Hct_dt, TBW, TBW_Osmoles, Osmolarity, ...
%     RBCF, RBCF_loss, RBCF_Osmoles, RBCF_Osmolarity, ...
%     NRBCF, NRBCF_Osmoles, NRBCF_Osmolarity, ...
%     Plasma_Osmoles, Plasma_Osmolarity, Osmoles_difference, Osmoles_change, ...
%     ECF, ECF_Osmoles, ECF_Osmolarity, ISF_P, ISF_Osmoles, ISF_Osmolarity, ...
%     Plasma_Dextrose_Osmoles, Plasma_Dextrose_Osmoles_Metabolized, Total_blood_loss, Calculated_blood_volume, ...
%     Fibrinogen_level, Fibrinogen_gain_dt, Fibrinogen_loss, Fibrinogen_pool, Fibrinogen_dilution_volume, ...
%     Adjusted_platelet_count, Platelets_gain, Platelets_loss, Platelets_pool, Uncorrected_platelets_count, ...
%     PT_dilution_curve_dt, INR, Colloid_compartment, ...
%     NFR, J_lymph, ...
%     RBC_transfusion_rate_dt, Plasma_transfusion_rate_dt, Platelet_transfusion_rate_dt, ...
%     Crystalloid_infusion_rate_dt, CPD_rate_calculator_infused_dt, AS_rate_calculator_infused_dt, Total_inert_fluid_transfused, ...
%     Fibrinogen_loss_CONSUMPTION_dt, BloodVolumeLossIteration_dt, ...
%     PO2_consumption_avg, cap_press_VenousEnd, Qb, PO2_capdir_avg, Cap_O2_conc_avg);

% MCHC_over_time(1:duration*N)=0;
% JqC_over_time(1:N*duration)=0 ; 
% JqC_over_time(1) = JqC(1) ;
% JqLF_over_time(1:N*duration)=0 ; 
% JqLF_over_time(1) = JqLF(1) ;
% 
% SaO2_over_time(1:50,NextCycle) = SaO2(1:50,OneCycle);
% PO2_consmp_over_time(1:50,NextCycle) = PO2_consmp(1:50,OneCycle);
% cap_press_over_time(1:50,NextCycle) = cap_press(1:50,OneCycle);
% pulm_cap_press_over_time(1:50,NextCycle) = pulm_cap_press(1:50,OneCycle);
% pulm_PO2_over_time(1:pulm_t_elem,NextCycle) = pulm_PO2(1:pulm_t_elem,OneCycle);
% 
% 
% Cap_O2_conc_over_time(1:50,NextCycle) = Cap_O2_conc(1:50,OneCycle);
% Arterial_PO2_over_time(1:50,NextCycle) = Arterial_PO2(1:50,OneCycle);


% end_Record_Overtime_module(cycle) = toc ;

% ----------------------------------------------------------------------
% ------- Uncomment to Save the values of each variable at each ----------
% ------- iteration of t for each cycle -----------------------------------
% ----------------------------------------------------------------------

% SBP(cycle)= max(Left_Ventricle(2,:)); % Systolic Blood Pressure
    if cycle == 1
        SBP(cycle)= max(Left_Ventricle(2,:)); % Systolic Blood Pressure

        DBP(cycle)= min(Pseg(1,:)); % Diastolic Blood Pressure
        MAP(cycle)=DBP(cycle)+(1/3)*(SBP(cycle)-DBP(cycle));
    
        CO_min(cycle)=min(Left_Ventricle(1,1:N)); % for cycle 1: ~40ml
        CO_max(cycle)=max(Left_Ventricle(1,1:N)); % for cycle 1: ~120ml
        
        R_heart_avg(1:4,cycle)=sum((R_heart(1:4,1:N)),2) / N ;

        VlV_avg(cycle) = sum([Left_Ventricle(1,1:N)]) / N ;
        PlV_avg(cycle) = sum([Left_Ventricle(2,1:N)]) / N ;
        QlV_avg(cycle) = sum([Left_Ventricle(3,1:N)]) / N ;
    
        VrV_avg(cycle) = sum([Right_Ventricle(1,1:N)]) / N ;
        PrV_avg(cycle) = sum([Right_Ventricle(2,1:N)]) / N ;
        QrV_avg(cycle) = sum([Right_Ventricle(3,1:N)]) / N ;
    
        VlA_avg(cycle) = sum([Left_Atrium(1,1:N)]) / N ;
        PlA_avg(cycle) = sum([Left_Atrium(2,1:N)]) / N ;
        QlA_avg(cycle) = sum([Left_Atrium(3,1:N)]) / N ;
    
        VrA_avg(cycle) = sum([Right_Atrium(1,1:N)]) / N ;
        PrA_avg(cycle) = sum([Right_Atrium(2,1:N)]) / N ;
        QrA_avg(cycle) = sum([Right_Atrium(3,1:N)]) / N ;
    
        Vbnch_avg(1:N_branch,cycle) = sum((Vbnch(1:N_branch,1:N)),2) / N ;
        Pbnch_avg(1:N_branch,cycle) = sum((Pbnch(1:N_branch,1:N)),2) / N ;
        Qbnch_inp_avg(1:N_branch,cycle) = sum((Qbnch_inp(1:N_branch,1:N)),2) / N ;
        Qbnch_out_avg(1:N_branch,cycle) = sum((Qbnch_out(1:N_branch,1:N)),2) / N ;
        R_brnch_art_avg(cycle,1:N_branch) = sum(R_brnch_art(1:N,1:N_branch)) / N ;
        R_brnch_vein_avg(cycle,1:N_branch) = sum(R_brnch_vein(1:N,1:1:N_branch)) / N ;
    
        Ra_avg(cycle) = sum(Ra(1:N)) / N ;
        La_avg(cycle) = sum(La(1:N)) / N ;
        Vseg_avg(1:N_seg,cycle) = sum((Vseg(1:N_seg,(1:N))),2) / N ;
        Pseg_avg(1:N_seg,cycle) = sum((Pseg(1:N_seg,(1:N))),2) / N ;
        Qseg_avg(1:N_seg,cycle) = sum((Qseg(1:N_seg,(1:N))),2) / N ;
    
        Vvein_avg(cycle) = sum(Vvein(1:N)) / N ;
        Pvein_avg(cycle) = sum(Pvein(1:N)) / N ;
        Qvein_avg(cycle) = sum(Qvein(1:N)) / N ;
    
        R_pulm_avg(cycle,1:N_pulm) = sum(R_pulm(1:N,1:N_pulm)) ./ N ;
        Vpulm_avg(1:N_pulm,cycle) = sum((Vpulm(1:N_pulm,(1:N))),2) / N ;
        Ppulm_avg(1:N_pulm,cycle) = sum((Ppulm(1:N_pulm,(1:N))),2) / N ;
        Qpulm_avg(1:N_pulm,cycle) = sum((Qpulm(1:N_pulm,(1:N))),2) / N ; 

    elseif SBP(cycle) == 0 && heartsync==0
        SBP(cycle)=SBP(cycle-1);
        length_last_heartcycle(cycle) = length_last_heartcycle(cycle-1);

        DBP(cycle)=DBP(cycle-1); % Diastolic Blood Pressure
        MAP(cycle)=MAP(cycle-1);
    
        CO_min(cycle)=CO_min(cycle-1); % for cycle 1: ~40ml
        CO_max(cycle)=CO_max(cycle-1); % for cycle 1: ~120ml    
        R_heart_avg(1:4,cycle)= R_heart_avg(1:4,cycle-1);
    
        VlV_avg(cycle)=VlV_avg(cycle-1);
        PlV_avg(cycle)=PlV_avg(cycle-1);
        QlV_avg(cycle)=QlV_avg(cycle-1);
    
        VrV_avg(cycle)=VrV_avg(cycle-1);
        PrV_avg(cycle)=PrV_avg(cycle-1);
        QrV_avg(cycle)=QrV_avg(cycle-1);
    
        VlA_avg(cycle)=VlA_avg(cycle-1);
        PlA_avg(cycle)=PlA_avg(cycle-1);
        QlA_avg(cycle)=QlA_avg(cycle-1);
    
        VrA_avg(cycle)=VrA_avg(cycle-1);
        PrA_avg(cycle)=PrA_avg(cycle-1);
        QrA_avg(cycle)=QrA_avg(cycle-1);
    
        Vbnch_avg(1:N_branch,cycle)=Vbnch_avg(1:N_branch,cycle-1);
        Pbnch_avg(1:N_branch,cycle)=Pbnch_avg(1:N_branch,cycle-1);
        Qbnch_inp_avg(1:N_branch,cycle)=Qbnch_inp_avg(1:N_branch,cycle-1);
        Qbnch_out_avg(1:N_branch,cycle)=Qbnch_out_avg(1:N_branch,cycle-1);
        R_brnch_art_avg(cycle,1:N_branch)=R_brnch_art_avg(cycle-1,1:N_branch);
        R_brnch_vein_avg(cycle,1:N_branch)=R_brnch_vein_avg(cycle-1,1:N_branch);
    
        Ra_avg(cycle)=Ra_avg(cycle-1);
        La_avg(cycle)=La_avg(cycle-1);
        Vseg_avg(1:N_seg,cycle)=Vseg_avg(1:N_seg,cycle-1);
        Pseg_avg(1:N_seg,cycle)=Pseg_avg(1:N_seg,cycle-1);
        Qseg_avg(1:N_seg,cycle)=Qseg_avg(1:N_seg,cycle-1);
    
        Vvein_avg(cycle)=Vvein_avg(cycle-1);
        Pvein_avg(cycle)=Pvein_avg(cycle-1);
        Qvein_avg(cycle)=Qvein_avg(cycle-1);
    
        R_pulm_avg(cycle,1:N_pulm)=R_pulm_avg(cycle-1,1:N_pulm);
        Vpulm_avg(1:N_pulm,cycle)=Vpulm_avg(1:N_pulm,cycle-1);
        Ppulm_avg(1:N_pulm,cycle)=Ppulm_avg(1:N_pulm,cycle-1);
        Qpulm_avg(1:N_pulm,cycle)=Qpulm_avg(1:N_pulm,cycle-1);   
        
    end

        heartsync = 0;


EDV(cycle)=CO_max(cycle);
SV(cycle) = CO_max(cycle)-CO_min(cycle); % for cycle 1: ~80ml
V_I_avg(cycle)= sum(V_I(1:N))/N;

Hct(cycle) = sum(Hct_dt(1:N))/N;
Hb_level_avg(cycle) = sum(Hb_level(1:N)) /N ;


% originally assumed Hr constant at 80, changed *80/60 to HR/sectomin
CO(cycle)=SV(cycle)*HR(cycle)/sectomin; % units: ml/sec
SystemicVascularResistance(cycle) = ( ( MAP(cycle) - Pvein_avg(cycle) ) / ( CO(cycle)*sectomin / 1000 ) ) ; % in PRU units, mmHg⋅min⋅mL --> multiply by 80 to get cgs units

Calculated_blood_volume_avg(cycle) = sum(Calculated_blood_volume(1:N)) /N ;

MCHC(cycle) = Hb_level_avg(cycle) / Hct(cycle) ;
Pdia_avg(cycle,1:4) = sum(Pdia(1:N,1:4))/N ;
P_systole_avg(cycle,1:4) = sum(P_systole(1:N,1:4))/N ;
P_chamber_avg(cycle,1:4) = sum(P_chamber(1:N,1:4))/N ;

K_t_tot_avg(cycle)= sum(K_t_tot_dt(1:N)) /N ;


% end_avgAnd_HR_module_pt1(cycle) = toc ;


% ----------------------------------------------------------------------
% ----------------------------------------------------------------------
%% Key "clinical" variables to save from Oxygenation Module ----------
% ---------------------------------------------------------------------
% ---------------------------------------------------------------------

% At the end of the Tissue oxygenation module we will want to save some
% variables that are "understandable" to most users. We will track:
% # Oxygen Delivery Rate (DO2 (mlO2 /min) )
% # Capillary Blood Flow Over time
% # Oxygen Extraction (Starting Capillary O2 pressure - Ending Capillary O2 pressure)


% ------------------------------------------------
% -------- Oxygen Delivery Rate (DO2 (mlO2 /min) )
% ------------------------------------------------

% Jamal original -------
% Ox_deliv(cycle)=Hct(cycle)*CO(cycle)*Hct_O2;
% ----------------------

% in jamal script:
% Ox_deliv_bleed(cycle_m)=Hct_avg(cycle_m)*Qbnch_bl_avg(cycle_m)*Hct_O2;

% Ox_deliv: units -> 
% Ox_deliv: ml_{O2}/min
% CO -> in ml/sec -> convert to L/min
% O2_Hb = 1.34 ; % unit: mLO2/g
% Hb_level_avg -> in g/dL -> convert to g/L
% PO2_t_solubility = mLO2/mL mmHg -> convert to ml02 / L / mmHg
% SaO2 = %
% PaO2 = P_EC_avg = Figure_54 -> O2 pressure in capillary elements -> range 30-90 mmHg -> maybe should be P_EC(1)
% Ox_deliv(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)/LtodL) * SaO2) + (P_EC_avg(cycle) * (PO2_t_solubility*LtomL) ) ; % ml/min
% Ox_deliv(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)/LtodL) * SaO2(cycle)) + (PaO2(1) * (PO2_t_solubility*LtomL) ) ; % ml/min
% Ox_deliv(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)/LtodL) * SaO2(cycle)) + (PO2_avg_plot(cycle) * (PO2_t_solubility*LtomL) ) ; % ml/min
% Ox_deliv(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)/LtodL) * (SaO2_avg(cycle))) + (PO2_avg_plot(cycle) * (PO2_t_solubility*LtomL) ) ; % ml/min
% Ox_deliv(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)/LtodL) * (SaO2_avg_Cycle(cycle))) + (PO2_cycleAvg_plot(cycle) * (PO2_t_solubility*LtomL) ) ; % ml/min
% Ox_deliv(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)/LtodL) * (SaO2_avg_Cycle(cycle))) + (Arterial_PO2(cycle) * (PO2_t_solubility*LtomL) ) ; % ml/min
Ox_deliv(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)*LtodL) * (SaO2_avg_Cycle(cycle))) + (Arterial_PO2(cycle) * (PO2_t_solubility*LtomL) ) ; % ml/min

% Ox_deliv_GeneralEquation(cycle)=(sectomin/LtomL)*CO(cycle)*(O2_Hb * (Hb_level_avg(cycle)/LtodL) * (SaO2_avg_Cycle(cycle))) ; % ml/min

Ox_deliv_perkg(cycle)= Ox_deliv(cycle)/weight ; % ml/(min*kg)

Qbnch_bl_avg(cycle)=(sum(Qbnch_out(2,1:N))/N)*(HR(cycle)/sectomin); % why times 80/60?

Ox_deliv_bleed(cycle)=Hct(cycle)*Qbnch_bl_avg(cycle)*Hct_O2;
 
% Jamal original -------
% Ox_deliv_bleed(cycle_m)=Hct_avg(cycle_m)*Qbnch_bl_avg(cycle_m)*Hct_O2;
% ----------------------

% Casey 8/7/24 ----
% I found this equation on google images -> multiply by CO??
VO2_O2consmp(cycle)= CO(cycle) * (Arterial_PO2(cycle)-Venous_PO2(cycle) ) ; % ml/(min*kg)


% ------------------------------------------------
% -------- Oxygen Extraction
% ------------------------------------------------

% ---------------------------------------------------------------
% ---------------------------------------------------------------
%% ---- Lactate Module -----
% ---------------------------------------------------------------
% ---------------------------------------------------------------

% # Following our discussion with Dr. Pittman and Kevin XXX we will be
% adding a pseudo-lactate module in order to have a parameter which clinicians can
% track as a surrogate of our oxygenation module
% # The overal concept will  be something like:
% * Run the Tissue Oxygenation module
% * Calculate a Venous pO2 (SvO2)
% * If SvO2 below "critical threshold" aerobic metabolism switches to
% anaerobic metabolism. Lactate is generated
% * Lactate is generated at a linear rate according to XXXXXXX
% * Lactate steady state is achieved with constant generation by muscle
% tissue and metabolisim
% * If SvO2 recovers, lactate generation STOPS as patient switches back to
% aerobic metabolism. Excess lactate is slowly metabolised

% Lactate curve of: https://onlinelibrary.wiley.com/doi/10.1155/2012/370697
% https://plotdigitizer.com/app

% Lactate units: mmol/L
% DO2 units: ml/min
% VO2 units: ml/min

% CV added final pt corresponding to 1000

if cycle >= equilibrationA && O2_module == 1 && cycle < (duration- O2ModuleFrequency)  %start plot originally defined as ~14,000 (start_bleed - 10*monit_cycles)

    % O2_deficit units:
    % PO2_consumption_avg_plot: mlO2/min
    % Ox_deliv: mlO2/min

    if mod(cycle,O2ModuleFrequency) == 0 

    % Given that experiemtnal data (https://link.springer.com/article/10.1007/s00134-004-2384-4)
    % Unclear what is the exact "critical DO2" at which Oxygen
    % deficit occurs. From the data and plotting the interpolated
    % values -> When O2 Delivery = 161 -> Lactate goes from 2.3 to
    % 2.5 (or is it 2.9 @ O2 of 134?). As this is the first "increase" lets just say that this
    % is the critical DO2?
    Critical_DO2 = 161; % or 134?
    
        if Ox_deliv(cycle) <= Critical_DO2 && O2_debt_tracker == 0
            PO2_consumption_body_baseline = PO2_consumption_body(cycle);
            O2_debt_tracker = 1;
        end

        if Ox_deliv(cycle) <= Critical_DO2 && O2_debt_tracker == 1
            % O2_deficit(cycle:cycle+O2ModuleFrequency) =  O2ModuleFrequency * (PO2_consumption_body_baseline - PO2_consumption_body(cycle));
            O2_deficit(cycle:cycle+O2ModuleFrequency) =  (PO2_consumption_body_baseline - PO2_consumption_body(cycle));
        elseif Ox_deliv(cycle) >= Critical_DO2 && O2_debt_tracker == 1
            % O2_deficit(cycle:cycle+O2ModuleFrequency) = O2ModuleFrequency * (PO2_consumption_body_baseline - PO2_consumption_body(cycle)) ;
            O2_deficit(cycle:cycle+O2ModuleFrequency) = (PO2_consumption_body_baseline - PO2_consumption_body(cycle)) ;
        else
            O2_deficit(cycle:cycle+O2ModuleFrequency) = 0;
        end

        if O2_deficit(cycle) > 0 || Oxygen_debt(cycle-1) > 0
            Oxygen_debt(cycle:cycle+O2ModuleFrequency) = Oxygen_debt(cycle-1) + O2_deficit(cycle) ; % ADD O2_deficit to have a "positive" debt
        else
            Oxygen_debt(cycle:cycle+O2ModuleFrequency) = Oxygen_debt(cycle-1) ;
        end
        % Set O2 debt(cycle+O2ModuleFrequency:duration) so that we re-write
        % remaining O2 debt to current value in case patient "expires"
        Oxygen_debt(cycle+O2ModuleFrequency:duration) = Oxygen_debt(cycle) ;


    % tissue_lactate(cycle:cycle+O2ModuleFrequency) = interp1(Lactate_table.DO2_lactate, Lactate_table.lactate_yvalue, Ox_deliv(cycle), "linear") ; 
    tissue_lactate(cycle:cycle+O2ModuleFrequency) = Grid_lactate(Ox_deliv(cycle)) ; 

        if tissue_lactate(cycle) >= 2.3
            % current_lactate(cycle) = interp1(Lactate_table.DO2_lactate, Lactate_table.lactate_yvalue, Ox_deliv(cycle), "linear") ; 
            current_lactate(cycle) = Grid_lactate(Ox_deliv(cycle)) ; 
            lactate_generation(cycle) = current_lactate(cycle) - current_lactate(cycle-1) ; 
        else
            lactate_generation(cycle) = lactate_clearance * LtodL * (1/sectomin) * (1/mintohr) ; 
        end
            lactate_metabolism(cycle) = lactate_clearance * LtodL * (1/sectomin) * (1/mintohr);  % 0.70 mmol/dL/h ;
            lactate_met_gen(cycle) = 2.3 - lactate_generation(cycle) - lactate_metabolism(cycle);

    end
end
 

% % ----------------------------------------
% Uncomment to Plot ------------------
% % Plot the curve of DO2 vs PO2 consumption (oxygen delivery vs. oxygen consumption)
% Oxygen_DVO2_v_VO2( ...
%     Ox_deliv, ...
%     PO2_consumption_cycle, ...
%     Venous_PO2, ... % Venous_PO2 = SvO2
%     tissue_lactate, ...
%     cycle, ...
%     phaseOne, phaseTwo, phaseThree, phaseFour, phaseFourB, phaseFive, duration)

% % ----------------------------------------

% ------------------------------------------------------------
% ------------------------------------------------------------
% --------- Lactate Module ------------------------------------
% ------------------------------------------------------------
% ------------------------------------------------------------

N_idx = 1:N;

Average_fluid_flux_perCapLength_JvC_avg(cycle) = mean(Average_fluid_flux_perCapLength_JvC(N_idx));
NFR_avg(cycle) = mean(NFR(N_idx));
NFR_sum(cycle) = sum(NFR(N_idx)) ;

J_bleed_sum(cycle)=sum(J_bleed(N_idx)) ;
J_res_sum(cycle)=sum(J_res(N_idx)) ;
J_lymph_sum(cycle) = sum(J_lymph(N_idx)) ;

V_ISF_onc_avg(cycle) = mean(V_ISF_onc(N_idx));

Qbnch_bl_avg(cycle) = mean(Qbnch_out(2,N_idx))*(HR(cycle)/sectomin);
J_res_avg(cycle)    = mean(J_res(N_idx)) ;
J_lymph_avg(cycle)  = mean(J_lymph(N_idx)) ;
J_lymph_at_capillary_avg(cycle) = mean(J_lymph_at_capillary(N_idx)) ;
Relative_LypmhFlow_avg(cycle) = mean(Relative_LypmhFlow(N_idx)) ;
Pbnch_tot_avg(cycle) = mean(Pbnch_tot(N_idx));
Vpl_avg(cycle) = mean(Vpl(N_idx)) ;
BloodVolumeLossIteration_avg(cycle) = mean(BloodVolumeLossIteration_dt(N_idx)) ;


% ----------------------------------------------------
% ----------------------------------------------------
% Variables used in O2 module ------------------------
% Seems like my Qb(t) is starting of ~e-9 rather than ~e-18
% ----------------------------------------------------
% ----------------------------------------------------

Blood_flow_scaling_factor=1.2e9;

if cycle <= equilibrationA
    % Qb_tm_avg(cycle)=sum(Qbnch_out(2,1:N))/N;
    Qb_tm_avg(cycle)=7.7e-9;
    Qb_pulm_avg(cycle)=sum(Qpulm(1,1:N))/N /(Blood_flow_scaling_factor) ; % ~5.85e-8
else 
    Qb_tm_avg(cycle)=sum(Qbnch_out(2,1:N))/N /(Blood_flow_scaling_factor); % 1.2e9 -> scaling factor from original Jamal code
    Qb_pulm_avg(cycle)=sum(Qpulm(1,1:N))/N /(Blood_flow_scaling_factor) ; % ~96
end

Qb_pulm(cycle+1) = Qb_pulm_avg(cycle) ;
Qb(cycle+1) = Qb_tm_avg(cycle) ; % velocity of blood flow in ml/sec

% K_t_tot_avg(cycle) = sum(K_t_tot_dt(1:N))/N;
K_t_tot_avg(cycle) = mean(K_t_tot_dt(N_idx));

% Himeno capillary velocity approximation:
% 1e-3 mm/ms -> 1mm/s -> 0.1cm/s
% cap_rad = 4e-4cm | cap_segment_length = 0.06cm / (0.001cm) = 60
% (4e-4)^2*60*0.1 = 3.0159e-06
% pi*(4e-4)^2*60*0.1
% cap_rad = 3.2e-4cm | cap_segment_length = 0.03cm / (0.03/50) = 50
% pi*(3.2e-4)^2*50*0.1 


% In Jamal script Qb is a volumetric flow rate (given ml/sec)
% In Himeno 2015, velocity of capillary is given as speed in mm/msec
% First convert volumetric flow rate to velocity (mm/msec)

% Originally Volume of capillary defined as:
% Volume_capillary(1) = 3.02e10-5 ; volume of a cylinder = pi * r^2 * h
% Volume_capillary(cycle) = pi * (cap_length_onc_mm) * (r_capillary(cycle) * cmtomm)^2 ; % in ul

% v_capillary_himeno = (cmtomm/sectoms) * Qb(cycle) / (pi * (r_capillary(cycle)^2)) ;
% But really we want cm per sec
% Volume_capillary(cycle) = pi * (cap_length_onc_mm) * (r_capillary_onc(cycle))^2 ; % in ul
% Volume_capillary_ml(cycle) = pi * (cap_length) * (r_capillary(cycle))^2 ; % in ml
% 
% v_capillary_cmPersec = Qb(cycle) / (pi * (r_capillary(cycle)^2)) ; % cm/sec
% 
% v_capillary_mmPersec = (cmtomm) * v_capillary_cmPersec ;
% v_capillary_mmPersec = (cmtomm/sectoms) * v_capillary_cmPersec ;


% ----------------------------------------------------
% ----------------------------------------------------
% ----------------------------------------------------

Pseg1_avg(cycle) = mean(Pseg(1,N_idx)) ;

CapO2conc_avg_plot(cycle) = mean(Cap_O2_conc_avg(N_idx));
PO2_tm_space_avg(cycle) = mean(PO2_cell_sum(N_idx)) ;
PO2_tm_capdir_avg(1:tissue_layers,cycle) = mean(PO2_capdir_avg(N_idx,:)); 

% R script variables that were converted to be calculated as "dt" and need
% an "avg" value over N cycles
TBW_avg(cycle) = mean(TBW(N_idx));
TBW_Osmoles_avg(cycle) = mean(TBW_Osmoles(N_idx));
Osmolarity_avg(cycle) = mean(Osmolarity(N_idx)) ;
INR_avg(cycle) = mean(INR(N_idx)) ;

% R script - Fluid Balance Variables to monitor (avg / per second)
Total_blood_loss_avg(cycle) = sum(Total_blood_loss(N_idx)) /N ;
Hb_loss_avg(cycle) = mean(Hb_loss(N_idx)) ;
Hb_pool_avg(cycle) = mean(Hb_pool(N_idx)) ;
Hb_gain_dt_avg(cycle) = mean(Hb_gain_dt(N_idx)) ;

RBCF_loss_avg(cycle) = mean(RBCF_loss(N_idx)) ;
RBCF_avg(cycle) = mean(RBCF(N_idx));
RBCF_Osmoles_avg(cycle) = mean(RBCF_Osmoles(N_idx));
RBCF_Osmolarity_avg(cycle) = mean(RBCF_Osmolarity(N_idx)) ;

NRBCF_Osmoles_avg(cycle) = mean(NRBCF_Osmoles(N_idx));
NRBCF_avg(cycle) = mean(NRBCF(N_idx));
NRBCF_Osmolarity_avg(cycle) = mean(NRBCF_Osmolarity(N_idx));

ISF_Osmoles_avg(cycle) = mean(ISF_Osmoles(N_idx));
ISF_avg(cycle) = mean(V_I(N_idx));

ISF_Osmolarity_avg(cycle) = mean(ISF_Osmolarity(N_idx)) ;

ECF_avg(cycle) = mean(ECF(N_idx)) ;
ECF_Osmoles_avg(cycle) = mean(ECF_Osmoles(N_idx));
ECF_Osmolarity_avg(cycle) = mean(ECF_Osmolarity(N_idx));

Plasma_Dextrose_Osmoles_avg(cycle) = mean(Plasma_Dextrose_Osmoles(N_idx)) ;
Osmoles_difference_avg(cycle) = mean(Osmoles_difference(N_idx)) ;
Plasma_Osmoles_avg(cycle) = mean(Plasma_Osmoles(N_idx)) ;
Plasma_Osmolarity_avg(cycle) = mean(Plasma_Osmolarity(N_idx)) ;

% --- Himeno ------
ISF_P_avg(cycle) = mean(ISF_P(N_idx)) ;
Pprot_I_onc_avg(cycle) = mean(Pprot_I_onc(N_idx)) ;
Q_ISF_avg(cycle) = mean(Q_ISF(N_idx)) ; % ug
Tot_transcap_fluid_flux_JvC_avg(cycle) = mean(Tot_transcap_fluid_flux_JvC_avg(N_idx)) ;

%  -----------------------------------------------------
% for i=1:capillary_segments_oncotic
%     qpl_avg(cycle,i)= sum(qpl(1:N,i)) /N ;
%     Vpl_axial_avg(cycle,i)= sum(Vpl_axial(1:N,i)) /N ;
%     EffectivePressure_axial_avg(cycle,i) = sum(EffectivePressure_axial(1:N,i)) /N ;
%     plasma_axial_hydrostatic_press_avg(cycle,i) = sum(plasma_axial_hydrostatic_press(1:N,i)) /N ;
%     Pprot_pl_axial_avg(cycle,i) = sum(Pprot_pl_axial(1:N,i)) /N ;
%     Cpl_axial_avg(cycle,i) = sum(Cpl_axial(1:N,i)) /N ;
% end

% Vectorized for improved speed
qpl_avg(cycle, :) = mean(qpl(N_idx, :), 1);
Vpl_axial_avg(cycle, :) = mean(Vpl_axial(N_idx, :), 1);
EffectivePressure_axial_avg(cycle, :) = mean(EffectivePressure_axial(N_idx, :), 1);
plasma_axial_hydrostatic_press_avg(cycle, :) = mean(plasma_axial_hydrostatic_press(N_idx, :), 1);
Pprot_pl_axial_avg(cycle, :) = mean(Pprot_pl_axial(N_idx, :), 1);
Cpl_axial_avg(cycle, :) = mean(Cpl_axial(N_idx, :), 1);
%  -----------------------------------------------------


Mean_EffectivePressure_avg(cycle) = sum(EffectivePressure_axial_avg(cycle,1:capillary_segments_oncotic)) /capillary_segments_oncotic ; % mean of the capillary (i.e. 1 axial distance)
% --- Himeno ------

Plasma_loss_rate_avg(cycle) = mean(Plasma_loss_rate(N_idx)) ;
Colloid_loss_rate_avg(cycle) = mean(Colloid_loss_rate(N_idx));
Colloid_compartment_avg(cycle) = mean(Colloid_compartment(N_idx)) ;

Plasma_dilution_percent_avg(cycle) = mean(Plasma_dilution_percent_dt(N_idx)) ;
PT_dilution_curve_avg(cycle) = mean(PT_dilution_curve_dt(N_idx));
INR_avg(cycle) = mean(INR(N_idx)) ;
Fibrinogen_gain_avg(cycle) = mean(Fibrinogen_gain(N_idx)) ;
Fibrinogen_loss_avg(cycle) = mean(Fibrinogen_loss(N_idx)) ;
Fibrinogen_dilution_volume_avg(cycle) = mean(Fibrinogen_dilution_volume(N_idx)) ;
Fibrinogen_level_avg(cycle) = mean(Fibrinogen_level(N_idx)) ;
Platelets_gain_avg(cycle) = mean(Platelets_gain(N_idx)) ;
Platelets_loss_avg(cycle) = mean(Platelets_loss(N_idx)) ;
Platelets_pool_avg(cycle) = mean(Platelets_pool(N_idx)) ;
Uncorrected_platelets_count_avg(cycle) = mean(Uncorrected_platelets_count(N_idx)) ;
Adjusted_platelet_count_avg(cycle) = mean(Adjusted_platelet_count(N_idx)) ;

Hb_gain_dt_avg(cycle) = mean(Hb_gain_dt(N_idx)) ;

Plasma_Dextrose_Osmoles_Metabolized_avg(cycle) = mean(Plasma_Dextrose_Osmoles_Metabolized(N_idx)) ;
Plasma_Dextrose_Osmoles_Metabolized_sum(cycle) = sum(Plasma_Dextrose_Osmoles_Metabolized(N_idx)) ;
Osmoles_change_avg(cycle) = mean(Osmoles_change(N_idx)) ;

% Pprot_pl_avg(cycle) = sum(Pprot_pl(N_idx)) /N ;
Pprot_pl_avg(cycle) = mean(Pprot_pl_art(N_idx));
Pprot_I_avg(cycle) = mean(Pprot_I(N_idx));
Plasma_dilution_percent_dt_avg(cycle) = mean(Plasma_dilution_percent_dt(N_idx));
Fibrinogen_gain_dt_avg(cycle) = mean(Fibrinogen_gain_dt(N_idx));
Fibrinogen_pool_avg(cycle) = mean(Fibrinogen_pool(N_idx));

Plasma_compartment_avg(cycle) = mean(Plasma_compartment(N_idx));

transfusion_check_sum(cycle) = mean(transfusion_check(N_idx));
loss_check_sum(cycle)        = mean(loss_check(N_idx));
NFR_check_sum(cycle)         = mean(NFR_check(N_idx));
lymph_check_sum(cycle)       = mean(lymph_check(N_idx));


Plasma_transfusion_rate_avg(cycle) = sum(Plasma_transfusion_rate_dt(N_idx)) ;

CPD_infusion_rate_mlsec(cycle) = sum(CPD_rate_calculator_infused_dt(N_idx)) ;
AS_infusion_rate_mlsec(cycle) = sum(AS_rate_calculator_infused_dt(N_idx)) ;
Total_inert_fluid_transfused_mlsec(cycle) = sum(Total_inert_fluid_transfused(N_idx)) ;
% Total_inert_fluid_transfused_sum (cycle) = Total_inert_fluid_transfused(N) ;
if cycle > 1
    % Total_inert_fluid_transfused_sum(cycle) = Total_inert_fluid_transfused_sum(cycle-1) + Total_inert_fluid_transfused(N) ;
    Total_inert_fluid_transfused_sum(cycle) = Total_inert_fluid_transfused_sum(cycle-1) + sum(Total_inert_fluid_transfused(1:N)) ;

    Total_Crystalloid_Infused(cycle) = Total_Crystalloid_Infused(cycle-1) + sum(Crystalloid_infusion_rate_dt(1:N)) ;
    Total_RBC_Infused(cycle) = Total_RBC_Infused(cycle-1) + RBC_transfusion_rate(cycle) ;
    Total_Plas_Infused(cycle) = Total_Plas_Infused(cycle-1) + Plasma_transfusion_rate(cycle) ;
    Total_Plt_Infused(cycle) = Total_Plt_Infused(cycle-1) + Platelet_transfusion_rate(cycle) ;
    % Total_WB_Infused(cycle) = Total_WB_Infused(cycle-1) + RBC_transfusion_rate(cycle) ;

end

% end_avgAnd_HR_module_pt3_avg(cycle) = toc ;


% Average Consumption per cycle -----
RBCF_loss_CONSUMPTION_avg(cycle) = mean(RBCF_loss_CONSUMPTION_dt(N_idx));
Fibrinogen_Consumption_avg(cycle) = mean(Fibrinogen_loss_CONSUMPTION_dt(N_idx));
Plasma_loss_CONSUMPTION_avg(cycle) = mean(Plasma_loss_CONSUMPTION_dt(N_idx));
Platelet_loss_CONSUMPTION_avg(cycle)= mean(Platelet_loss_CONSUMPTION_dt(N_idx)) ;

% ---------------------------------------------------

% Calculate Cardiac Index using the Du Bois formula for body surface area:
% Du Bois D, Du Bois EF (Jun 1916). "A formula to estimate the approximate surface area if height and weight be known". Archives of Internal Medicine 17 (6): 863-71. PMID 2520314. Retrieved 2012-09-09.
% CardiacIndex(cycle)= CO(cycle) / BodySurfaceArea ;
% I think my "1.5" value for cardiac index is in L/min/m^2, but CI above is
% ml/sec / m^2
% CO(600) * HR(600)
% 98 * 104 = 10288 ml
% CO(600) * HR(600) / LtomL
% CardiacIndex(cycle)= (CO(cycle)*HR(cycle) / LtomL) / BodySurfaceArea ;
CardiacIndex(cycle)= CO(cycle) * (sectomin/LtomL) * (1 / BodySurfaceArea) ;


% Calculate Shock Index -> HR / SBP 
% Group I < 0.6
% 0.6 <= Group II < 1.0
% 1.0 <= Group III < 1.4
% Group IV >= 1.4
shockindex(cycle) = HR(cycle)/SBP(cycle) ;


% --------------------------------------------------------------------------
% --------------------------------------------------------------------------
% --- Start of adjust heart rate, Cardiac Output, and SVR (R_bleed) module ---
% --------------------------------------------------------------------------
% --------------------------------------------------------------------------

if cycle >= equilibrationB
    % Initial blood volume defined here to account for changes in volume
    % distribution --> See 20230224_slides -> otherwise percentblood loss
    % increases before bleeding starts
    Initial_blood_volume = Calculated_blood_volume_avg(equilibrationB-1) ; 
    percentbloodloss(cycle) = (1 - ( Calculated_blood_volume_avg(cycle) / Initial_blood_volume ) ) * 100 ;
  if cycle < surgical_hemostasis % start of "if cycle >= start_bleed && cycle < phaseThree" -> HR from field to ED

    % https://journals.lww.com/jtrauma/Fulltext/2006/02000/Heart_Rate_Variability_and_Its_Association_with.19.aspx 
    % Seems like HR can change by ~6 beats during trauma

    % Calculate a change in HR every ~10 sec (length of EKG)
    % if cycle == tensec(cycle==tensec)
    if mod(cycle,10) == 0
        % if percentbloodloss(cycle) <= 0 
        if percentbloodloss(cycle) <= 0
            HR_update = HR_resting ;
        elseif percentbloodloss(cycle) < 15
            HR_update=1.579*(percentbloodloss(cycle)) + HR_resting ;
        elseif percentbloodloss(cycle) >= 15 && percentbloodloss(cycle) < 30
            % HR_update = interp1(ATLSHR.BloodLossPercent, ATLSHR.PulseRate, percentbloodloss(cycle), "linear");
            HR_update = Grid_ATLSHR(percentbloodloss(cycle));
        elseif percentbloodloss(cycle) >= 30 && percentbloodloss(cycle) < 40
            % HR_update = interp1(ATLSHR.BloodLossPercent, ATLSHR.PulseRate, percentbloodloss(cycle), "linear");
            HR_update = Grid_ATLSHR(percentbloodloss(cycle));
        else
            HR_update = 1.579*(percentbloodloss(cycle)) + 75.26 ;
            % HR_update = 1.579*(percentbloodloss(cycle)) + HR_resting ;
        end

        % Add +-6bpm noise to HR and then take the average of "new" HR and the resting_HR to avoid big jumps from resting HR to bleeding HR
        HR(cycle+1:cycle+(sectomin/6))=round(6.0 * randn(1, 1) + (HR(cycle - (sectomin/6) + 1:cycle) + HR_update) / 2);

    end
 
  elseif cycle >= surgical_hemostasis % start of pt at "resting HR" after hemostasis
    if mod(cycle,10) == 0
        
        % HR(cycle+1:cycle+(sectomin/6)) = HR_resting ;
        % 
        % CASEY ADDED -- 1/27/25 -> I'm worried that maybe the HR is
        % jumping too quickly which is causing the oscillations in SBP that
        % have been giving me tons of trouble. So Once hemostasis is
        % achieved i want HR to more gradually get back to baseline 
        % Casey chose 20 beats here as randn = Guassian mean0,sd=1 -> 99%tile is ~3 -> so 6*3 = ~18 bpm fluctuation possible
        HR_update = HR_resting;
        if HR(cycle-1) > HR_resting+20 
            HR_update = HR(cycle-1) * exp(-0.0009);
        end
        % Add +-6bpm noise to HR separately
        HR(cycle+1:cycle+(sectomin/6)) = round(6.0*randn(1,1) + HR_update);

    end % end of: mod(cycle,10) == 0

  end % end of "if cycle >= phaseThree && cycle < surgical_hemostasis" -> HR from ED to hemostasis  

    HR(cycle) = min(max(HR(cycle), HRminAllowed), HRmaxAge);

end % end of if cycle > equilibrationB 

% end_avgAnd_HR_module_pt4_HR(cycle) = toc ;

% ------------------------------------------------------------
% ------------------------------------------------------------
% ------ Bleeding Rate determined by changes in Hemostatic factor and SBP ------
% ------------------------------------------------------------
% ------------------------------------------------------------

if cycle == equilibrationC-10
    SBP_normalization = SBP(equilibrationC-10)/120 ; 
    TVR_normalized = SBP_normalization*TVR ; % Scale to Start SBP

    HemostaticFactor_table_normalized = table(TVR_normalized,Hemostatic_factor_curve,'VariableNames',{'TVR_normalized','Hemostatic_factor_curve'}) ;
    Hemostatic_factor_HiddenBleed_table = table(TVR_normalized,Hemostatic_factor_HiddenBleed_curve,'VariableNames',{'TVR_normalized','Hemostatic_factor_HiddenBleed_curve'}) ;
    Grid_HemostaticFactor_normalized = griddedInterpolant(HemostaticFactor_table_normalized.TVR_normalized, HemostaticFactor_table_normalized.Hemostatic_factor_curve, 'linear', 'none');
    Grid_HF_hidbld = griddedInterpolant(Hemostatic_factor_HiddenBleed_table.TVR_normalized, Hemostatic_factor_HiddenBleed_table.Hemostatic_factor_HiddenBleed_curve, 'linear', 'none');

    % --------------------------------
    % ChatGPT optimized code instead of re-calculating Average SBP Binned:
    window_size         = 30; 
    rolling_sum         = sum(SBP(cycle-window_size:cycle));
    rolling_INR         = sum(INR_avg(cycle-window_size:cycle));
    rolling_fibrinogen  = sum(Fibrinogen_level_avg(cycle-window_size:cycle));
    rolling_plt         = sum(Adjusted_platelet_count_avg(cycle-window_size:cycle));
    % --------------------------------

end


if cycle >= equilibrationC

    % Compute moving average of SBP using rolling sum
    rolling_sum = rolling_sum + SBP(cycle) - SBP(cycle - window_size);  % Update sum
    AverageSBP_binned = rolling_sum / window_size;  % Compute the moving average
    SBP_binned_record(cycle)=AverageSBP_binned;


    % ------------------------------------------
    % ------------------------------------------
    % PAMPer Trial - Coagulopathy effect on bleeding
    % ------------------------------------------
    % ------------------------------------------
    % 2/16/2026: Jansen and I were thinking about how to model the PAMPer trial, and
    % one of the limitations that we see is that Plasma is supposed to
    % "fix" coagulopathy which is how it improves pre-hospital trauma.
    % Yet, in our sim we were seeing Plasma leading to a dilutional effect
    % on Hemoglobin, rather than leading to coagulation improvement.
    % ---> So our thought was that we will have patients "turn on" the
    % hidden bleed parameter if their INR >= 2 or fibrinogen <= 50
    % (suggesting they have coagulopathy which would lead to increased bleeding
    % ---> then if plasma improves Fibrinogen/INR that will then switch the
    % person back and "turn off" the hidden bleed hemostatic factor
    % "correcting" their coagulopathy

    % if strcmp(resusstrategy(1),"ResusPAMPer") == 1
        rolling_plt = rolling_plt + Adjusted_platelet_count_avg(cycle) - Adjusted_platelet_count_avg(cycle - window_size);
        Average_plt_binned = rolling_plt / window_size;
        Platelet_binned_record(cycle) = Average_plt_binned;
        
        rolling_INR = rolling_INR + INR_avg(cycle) - INR_avg(cycle - window_size);  % Update sum
        AverageINR_binned = rolling_INR / window_size;  % Compute the moving average
        INR_binned_record(cycle)=AverageINR_binned;

        rolling_fibrinogen = rolling_fibrinogen + Fibrinogen_level_avg(cycle) - Fibrinogen_level_avg(cycle - window_size);  % Update sum
        Average_fib_binned = rolling_fibrinogen / window_size;  % Compute the moving average
        Fibrinogen_binned_record(cycle)=Average_fib_binned; 

        h_thr = Grid_INR_Comp(AverageINR_binned);
        f_Fg  = Grid_Fib_Comp(Average_fib_binned);
        g_Plt = Grid_Plt_Comp(Average_plt_binned);

        h_thr_record(cycle) = h_thr;
        f_Fg_record(cycle)  = f_Fg;
        g_Plt_record(cycle) = g_Plt;

        % Thrombin gates (multiplicative); fibrin and platelets substitute (additive)
        H_comp = h_thr * (Hcomp_wF*f_Fg + Hcomp_wP*g_Plt);
        H_comp = min(1, max(0, H_comp));
        H_comp_record(cycle) = H_comp;

        % --- Effect 2: coagulopathy is a separate multiplier, independent of the curve above ---
        % Coag_multiplier = H_comp ;
        Coag_multiplier = 1 / max(H_comp, max_coag_clamp) ;   % H = 1 -> 1.0 (no effect); H = 0.5 -> 2.0x worse coagulopathy
        Coag_mult_record(cycle) = Coag_multiplier ;
         

    % --- Effect 1: anatomic occult bleed selects the Hirschberg curve  ---    
    if HiddenBleed(cycle)==0
        % --------------------------
        % Hidden Bleed OFF ----------
        % ---------------------------
        % Hemostatic_factor(cycle) = interp1(HemostaticFactor_table_normalized.TVR_normalized, HemostaticFactor_table_normalized.Hemostatic_factor_curve, SBP_binned_record(cycle), "linear") ;
        Hemostatic_factor(cycle) = Grid_HemostaticFactor_normalized(SBP_binned_record(cycle));
        HemostaticCorrection =  Coag_multiplier * Hemostatic_factor(cycle) * (AverageSBP_binned/SBP(phaseOne-5)) ;

    elseif HiddenBleed(cycle)==1

        % --------------------------
        % Hidden Bleed ON ----------
        % ---------------------------
        % Hemostatic_factor_HiddenBleed(cycle) = interp1(Hemostatic_factor_HiddenBleed_table.TVR_normalized, Hemostatic_factor_HiddenBleed_table.Hemostatic_factor_HiddenBleed_curve, SBP_binned_record(cycle), "linear") ;
        Hemostatic_factor_HiddenBleed(cycle) = Grid_HF_hidbld(SBP_binned_record(cycle)) ;
        % HemostaticCorrection_HiddenBleed =  Coag_multiplier * Hemostatic_factor_HiddenBleed(cycle) * (AverageSBP_binned/SBP(phaseOne-5)) ;
        HemostaticCorrection =  Coag_multiplier * Hemostatic_factor_HiddenBleed(cycle) * (AverageSBP_binned/SBP(phaseOne-5)) ;

    end

    % Momentum factor:
    % https://pubmed.ncbi.nlm.nih.gov/6663021/#:~:text=AV-interval%20changes%20started%20after,0.25%20s%20in%20the%20human.
    % Time delays in human baroreceptor reflex
    % With fixed HR: Arterial pressure changes started after 2-3 sec

    % % So mometum factor whill look at last ~3-5 seconds of SBP?
    ChangeInSBP_simulation = SBP(cycle-5) - SBP(cycle) ;

    % MomentumFactor(cycle) = interp1(MomentumFactor_table.ChangeInSBP, ...
    %     MomentumFactor_table.Mometum_Factor_curve, ChangeInSBP_simulation, "linear") ;
    MomentumFactor(cycle) = Grid_MF(ChangeInSBP_simulation);


    % Introduce 10% randomness of initial bleed    
    RandNum_1neg1=((1+1)*rand(1,1) -1);
    % RandomBleed(cycle) = MomentumFactor(cycle) * ( (0.1 * J_bleed_initial)*RandNum_1neg1 );
    RandomBleed(cycle) = (0.1 * J_bleed_initial)*RandNum_1neg1;
    % RandomBleed(cycle) = 0;

    % % ---------------- Endotheliopathy of Trauma ----------------
    % % shockindex(cycle) was computed earlier this cycle: HR(cycle)/SBP(cycle)
    % if Stoch_Endothel_onoff == 1
    %     EoT_dose  = max(0, shockindex(cycle) - EoT_SI_thresh) ;
    %     EoT_dE    = EoT_k_on * EoT_dose * (1 - EoT_state) - EoT_k_off * EoT_state ;
    %     EoT_state = min(max(EoT_state + EoT_dE, 0), 1) ;
    % else
    %     EoT_state = 0 ;
    % end
    % 
    % AmntPlasmFiltered = AmntPlasmFiltered_start * (1 + (EoT_gain_K  - 1) * EoT_state) ;
    % Gp                = Gp_start                * (1 + (EoT_gain_Gp - 1) * EoT_state) ;
    % EoT_R_art_factor  = 1 - EoT_gain_vaso * EoT_state ;
    % 
    % EoT_state_track(cycle)   = EoT_state ;
    % EoT_vaso_track(cycle)    = EoT_R_art_factor ;
    % Gp_track(cycle)          = Gp ;
    % AmntPlsFilt_track(cycle) = AmntPlasmFiltered ;

end % end of: if cycle >= equilibrationC


if (cycle < equilibrationC) % cycle start bleed = equilibration (1500sec)
        J_bleed_avg(cycle+1)=0;   % We could probably remove this line to speed up the code slightly...
elseif (cycle>= equilibrationC-1 && cycle < DefinedBleedTime ) 
    % from start of bleeding until EMS arrives
    if mod(cycle,sectomin/4)==0
        J_bleed_avg(cycle+1:cycle+15) = J_bleed_initial + RandomBleed(cycle);  % J_bleed initial is defined as ml/sec        
    end


elseif (cycle >= DefinedBleedTime && cycle < surgical_hemostasis )
    % Ongoing bleeding until surgical hemostasis
    if mod(cycle,sectomin/2)==0
        J_bleed_avg(cycle+1:cycle+31) = J_bleed_initial * HemostaticCorrection + RandomBleed(cycle);
    end

elseif (cycle >= surgical_hemostasis && cycle < phaseFive ) 
    % bleeding every 30 sec between minute 160-180
       stp1 = ((cycle/sectomin) - surgical_hemostasis_min)/10 ;
       denom = 1+0.1*exp(1+stp1) ;
       J_bleed_avg(cycle) = J_bleed_avg(surgical_hemostasis-1)/denom ;

elseif (cycle >= phaseFive) 
    % Recovery Phase at t = 180min
      J_bleed_avg(cycle) = (J_bleed_avg(cycle-1)*(0.9^(1/sectomin))) ; 
end 


% ------------------------------------------------------------
% ------------------------------------------------------------
% ------ Bleeding Rate determined by changes in Hemostatic factor and SBP ------
% ------------------------------------------------------------
% ------------------------------------------------------------


% ------------------------------------------------------------
% ------ Change in Systemic Vein Resistance w/ change in Volume ------
% ------------------------------------------------------------


% 7-4-23 -> attempt at changing resistance during bleeding?
if cycle > equilibrationA
    % R_systemic_vein(cycle) = R_systemic_vein(cycle-1) * HemostaticCorrection ;
    % R_systemic_vein(cycle) = R_systemic_vein(1) * mu_r ;
    R_systemic_vein(cycle) = R_systemic_vein(1) * (Calculated_blood_volume_avg(cycle-1)/Initial_Blood_Volume) ;
    % Esv(cycle)=0.0057 * (Calculated_blood_volume_avg(cycle-1)/Calculated_blood_volume(1)); % lower Elastance -> lower

    
    % assuming a 70kg male -> 70*25 = 1750ml
    % @ 15% loss -> 0.85*1750 =  ~1480
    % 10gk/ml -> 70*10 = 700
    % @ 40% blood loss -> 0.6*1750 = 1050 
    % @ 60% blood loss -> 0.4*1750 = 700
    % given wiggle room of ~300 ml 
    % if percentbloodloss(cycle)>0 && percentbloodloss(cycle)<15
    if percentbloodloss(cycle)>0 && percentbloodloss(cycle)<=40 && V0_vein(cycle-1)>(10*weight)
       V0_vein(cycle) = V0_vein(1) * (1-percentbloodloss(cycle)/100) ;
    elseif percentbloodloss(cycle)>40 || V0_vein(cycle-1)<=(10*weight)
       % Per: https://journals.physiology.org/doi/full/10.1152/advan.00050.2015 
       % Experimentally, near-maximal venoconstriction with norepinephrine can shift nearly 15–20 ml/kg of blood volume (nearly 1.5 liters in adults) (5, 22, 24) from being unstressed to stressed. 
       V0_vein(cycle)= (25-15) * weight ; % mobilize 15 ml/kg of blood volume so that "resting" blood volume is now only 10%
       % V0_systemic_vasculture(cycle)= 0.15*Calculated_blood_volume(1) ; % mobilize 15 ml/kg of blood volume so that "resting" blood volume is now only 10%
    else
        V0_vein(cycle) = V0_vein(1);
    end

end
% 7-4-23

% ------------------------------------------------------------
% ------ Change in Systemic Vein Resistance w/ change in Volume ------
% ------------------------------------------------------------


% ------------------------------------------------------------
% ------------------------------------------------------------
% ------ changes in V0 ------
% ------------------------------------------------------------
% ------------------------------------------------------------
% if cycle >= equilibrationC
% if cycle >= equilibrationB
% 
% % I am trying to figure out why we keep getting the spike. One thing that I
% % thought of is maybe during trauma the contractility changes -> which
% % means the ESPVR curve should change. Reading around the Barnea and
% % Sheffer paper and what they cite, they cit Maughan 1979, and sunagawa
% % 1983. Maughan has a figure showing that V0 fluctuates overtime so I
% % implemented that. I tried implementing a V0 change with ischemia per pt
% % #2/sunagawa 1983, but seemed too complicated and my approximation kept
% % failing so I will not include this.
% 
% % 1. Each cycle there will be random variation in V0 LV and RV (according to Maughan Vd vs. time)
% %       https://www.ahajournals.org/doi/epdf/10.1161/01.RES.44.3.309
% % 2. Per sunagawa 1983 -> ESPVR should change w/ ischemia → Emax doesn’t change with ischemia (fig. 6), V0 does (fig 5)
% %       https://www.ahajournals.org/doi/epdf/10.1161/01.RES.52.2.170
% 
%     Vd_Ejecting_mean = 14.4;
%     % Vd_Ejecting_mean = 14.4 ;
%     Vd_Ejecting_std = 6.0;
%     Vd_Ejct_Vol = ( ((Vd_Ejecting_mean+Vd_Ejecting_std)-(Vd_Ejecting_mean-Vd_Ejecting_std))*rand + (Vd_Ejecting_mean-Vd_Ejecting_std) ) ;
%     % 14.4 + (14.4-20) * rand(N,1)
%     % Vd_Ejct_Vol =  20.4 + (20.4-8.4) * rand(1,1);
% 
%     New_V0_RV = [Vd_Ejct_Vol, (Vd_Ejct_Vol/V0(1))*V0(2)];
% 
%     % V0_cyc(cycle,1:4)=  [New_V0_LV_RV(1), New_V0_LV_RV(2), V0(3), V0(4)] ;
%     V0_cyc(cycle,1:4)=  [V0(1), New_V0_RV(2), V0(3), V0(4)] ;
%     V0 = V0_cyc(cycle,1:4);
% 
%     % % The regression equation for the pooled data is: AVO= 50.7R m - 0.6 (r = 0.944, n = 28, P <0.001).
%     % % Rm = extent of ischemia -> I will "approximate" as by % decrease in SBP
%     % Rm = 1 - (SBP(cycle) / SBP(equilibrationB-5)) ;
%     % if Rm > 0.5
%     %     Rm = 0.5;
%     % end
%     % Delta_Vd_Ejecting_mean = (1-MomentumFactor(cycle)) * ( 50.7*Rm - 0.6 ) ;
%     % Vd_Ejecting_mean = Vd_Ejecting_mean - Delta_Vd_Ejecting_mean ;
%     % if Vd_Ejecting_mean < 8.4
%     %     Vd_Ejecting_mean = 8.4;
%     % end
%     % 
%     % Vd_Ejecting_avg(cycle) = Vd_Ejecting_mean;
%     % Current_ESPVR(cycle) = ESPVR(cycle) / ESPVR(equilibrationB-5) ; 
% 
% end

% ------------------------------------------------------------
% ------------------------------------------------------------
% ------ changes in V0 ------
% ------------------------------------------------------------
% ------------------------------------------------------------




% ------------------------------------------------------------
% ------------------------------------------------------------
% ------- Start of ReInitialize Variables which are changed by HR ----
% ------- SecPerBeatPerCycle, tmax, delay 
% ------------------------------------------------------------
% ------------------------------------------------------------

if cycle >= equilibrationA     
    secperbeat=sectomin/HR(cycle);
    SecPerBeatPerCycle(cycle+1)= secperbeat/N ; % -> should be Heartbeats per sec per cycle of N
    
    % CV: reviweing 2-4-25 -> 
    % Jamals original code: --------- 
    % tmax(cycle+1)=round((400-1.8*HR(cycle))/(N*SecPerBeatPerCycle(cycle+1)));
    % delay(1:2)=round(0.160/(sectomin/(HR(cycle))/ N));
    % ------------------------------------
    tmax(cycle+1)=round(secperbeat*N,0);
    delay(3:4)=0;

    % CV (6/3/25) -> Could not find reference for where I got this equation
    % delay(1:2)=round(-0.351*HR(cycle) + 176.7,0) ;    
    % Updated w. reference:
    % --- Reference 4 ----
    % https://pmc.ncbi.nlm.nih.gov/articles/PMC4532042/
    % PR Interval Behavior During Exercise Stress Test
    % Jae Ung Lee  et al., 1995
    if ptsex == 0
        delay(1:2) = round(-0.52 * HR(1) + 209) ; % --> delay range from HR50-120 == 154 - 173
    else 
        delay(1:2) = round(-0.43 * HR(1) + 207) ; % --> delay range from HR50-120 == 151 - 181
    end

end % end of if cycle >= equilibrationA

% end_avgAnd_HR_module_pt5_RbleedSecbeat(cycle) = toc ;


% ----- Testing calculation of ESPVR (6-30-23) -----
% ESPVR: End systolic pressure volume relation

[VlV_min_val(cycle), index_of_min] = min(Left_Ventricle(1,1:N)) ;
% VlV_at_max(cycle) = VlV(index_of_max) ;
PlV_at_min(cycle) = Left_Ventricle(2,index_of_min) ;
ESPVR(cycle) = PlV_at_min(cycle) / VlV_min_val(cycle) ;

% ----- Testing calculation of ESPVR (6-30-23) -----

% % ReInitialize Variables which are changed by R_bleed -> r_capillary
% r_capillary(cycle+2) = ( (8 * viscos_fac * cap_length) / (pi*R_bleed(cycle+2)) ) ^ (1/4) ;
r_capillary(cycle+2) = r_capillary(1) ;
% R_bleed = 12 -> 0.2122 | R_bleed = 120 = 0.1193 | R_bleed = 1.2 = 0.3774 | R_bleed = 1200 = 0.067 |


if cycle == equilibrationA + 10
% if cycle == 1

% slopes below come from: 
% Framingham Heart Study, Franklin et al. 1997; 
% https://www.ahajournals.org/doi/full/10.1161/01.CIR.96.1.308
% The four slopes come from:
% These individuals were then divided into four groups according to recorded SBP at the index examination: 
% Table 2. ANOVA Comparing Regression Lines of Each Blood Pressure Component With Age, Between SBP Groups, Overall Cohort, and by Sex
% group 1, <120 mm Hg -> "optimal"
% group 2, 120 to 139 mm Hg -> "normal and high normal"
% group 3, 140 to 159 mm Hg
% group 4, ≥160 mm Hg.

    if ptsex == 0 % male
        SBP_age_slope = 0.47 ;
        % SBP_age_slope = 0.61 ;
        % SBP_age_slope = 1.22 ;
        % SBP_age_slope = 2.29 ;
    else % female
        SBP_age_slope = 0.62 ;
        % SBP_age_slope = 0.89 ;
        % SBP_age_slope = 1.14 ;
        % SBP_age_slope = 1.73 ;
    end

    if PtAge > 30
        AgeCorrectSBP = SBP(cycle) + SBP_age_slope*(PtAge-30) ;
        % AgeCorrectSBP = SBP(1) + SBP_age_slope*(PtAge-30) ;
    else 
        AgeCorrectSBP = SBP(cycle) ;
    end

    AgeElastanceModifier = AgeCorrectSBP / SBP(cycle) ;

    a0_trans = a0_trans * AgeElastanceModifier ; % elastance of aortic segment
    a1_trans = a1_trans * AgeElastanceModifier ;
    a2_trans = a2_trans * AgeElastanceModifier ;
    a3_trans = a3_trans * AgeElastanceModifier ;
    
    
    En_LeftVentricle = AgeElastanceModifier * En_LeftVentricle; % elastance of heart chamber (LV)
    En_rightvent = AgeElastanceModifier * En_rightvent ; % elastance of right ventricle
    En_Atrium = AgeElastanceModifier * En_Atrium ; % elastance of right ventricle
    
    Esv = Esv*AgeElastanceModifier ;
    Eb = AgeElastanceModifier * [1.75,0.7,0.467,0.27,0.35,1.4,0.35]; % elastance of a arterial branch
    E_pulm = E_pulm * AgeElastanceModifier; % elastance of a pulmonary circuit

end
% tmp ------ 7-23-23

% ------------------------------------------------------------
% ------------------------------------------------------------
% ------- End of ReInitialize Variables which are changed by HR ----
% ------- SecPerBeatPerCycle, tmax 
% ------------------------------------------------------------
% ------------------------------------------------------------

% end_avgAnd_HR_module(cycle) = toc ;


% end_colconc_oncpress_module(cycle) = toc ;

% -------------------------------------------------------------------------------------------
% ------- End of colloid concentration and oncotic pressure / fluid_transf.m module --------
% -------------------------------------------------------------------------------------------


% Casey added blood viscosity module ---------
 CapillaryDiameter_um = (r_capillary(cycle)*2) * 10000; %Capillary diameter in micrometers
 viscfacrel45 = 220 * exp(-1.3*CapillaryDiameter_um) + 3.2 - 2.44*exp(-0.06 * CapillaryDiameter_um^(0.645) ) ;
 Cvar = (0.8 + exp(-0.075*CapillaryDiameter_um) ) * (-1 + ( 1/(1 + (10^-11)*CapillaryDiameter_um^12 ) ) ) + ( 1/(1 + (10^-11)*CapillaryDiameter_um^12 ) ) ; % D in micrometers -> D = tube diameters  between 10-1000um
 viscfactrel = 1 + (viscfacrel45 - 1) * ( ( (1-Hct(cycle))^Cvar - 1) / ( (1-Hct_start)^Cvar - 1) ) ;
 relative_apparent_viscosity = viscos_fac*viscfactrel;
 
CapillaryDiameter_over_time(cycle) = CapillaryDiameter_um ;
viscfacrel45_over_time(cycle) = viscfacrel45 ;
Cvar_over_time(cycle) = Cvar ;
viscfactrel_over_time(cycle) = viscfactrel ;
relative_apparent_viscosity_over_time(cycle) = relative_apparent_viscosity ;

% viscos_fac = 0.31855 * relative_apparent_viscosity_over_time(cycle) ;
u_r_avg(cycle) = 0.32 * exp(2.6*Hct(cycle)) ;


% Casey added blood viscosity module ---------


% --------------------------------------------------------------------------
% --------------------------------------------------------------------------
% --- End of adjust heart rate, Cardiac Output, and SVR (R_bleed) module ---
% --------------------------------------------------------------------------
% --------------------------------------------------------------------------

% end_viscosity_module(cycle) = toc ;

% if cycle >= 1
if cycle > 1
    Total_blood_loss_sum(cycle) = Total_blood_loss_sum(cycle-1) + (Total_blood_loss(N) - Total_blood_loss(2)) ;
    ThirdSpacing_Vol_sum(cycle) = ThirdSpacing_Vol_sum(cycle-1) + sum(ThirdSpacing_Vol(1:N));
end

RBCF_loss_sum(cycle) = sum(RBCF_loss(1:N)) ;
Hb_loss_sum(cycle) = sum(Hb_loss(1:N)) ;
Plasma_loss_rate_sum(cycle) = sum(Plasma_loss_rate(1:N)) ;
Colloid_loss_rate_sum(cycle) = sum(Colloid_loss_rate(1:N)) ;
Colloid_compartment_sum(cycle) = sum(Colloid_compartment(1:N)) ;
Plasma_Dextrose_Osmoles_sum(cycle) = sum(Plasma_Dextrose_Osmoles(1:N)) ;
Osmoles_difference_sum(cycle) = sum(Osmoles_difference(1:N)) ;
Fibrinogen_gain_sum(cycle) = sum(Fibrinogen_gain(1:N)) ;
Fibrinogen_loss_sum(cycle) = sum(Fibrinogen_loss(1:N)) ;
Platelets_gain_sum(cycle) = sum(Platelets_gain(1:N)) ;
Platelets_loss_sum(cycle) = sum(Platelets_loss(1:N)) ;
Platelets_pool_sum(cycle) = sum(Platelets_pool(1:N)) ;

Cpl_avg(cycle) = sum(Cpl_body(1:N))/N;
C_I_avg(cycle) = sum(C_I_body(1:N))/N;

Total_blood_protein_sum(cycle) = Total_blood_protein(N);
Protein_fromPlasma_sum(cycle) = Protein_frm_plas_in_Plasma_unit(N);
Protein_fromRBC_sum(cycle) = Protein_frm_plas_in_RBC_unit(N);
Protein_fromPlt_sum(cycle) = Protein_frm_plas_in_PLT_unit(N);
Total_blood_protein_lost(cycle) = Protein_lost_bleeding(N);

K_CapPerm_avg(cycle) = sum(K_CapPerm(1:N))/N;
JqC_avg(cycle)=sum(JqC(1:N))/N;
JqLF_avg(cycle)=sum(JqLF(1:N))/N;

Enor_cycle_avg(cycle,:)=sum(Enor_cycle_avg(1:N,:))/N;


if cycle>1
    Prehospital_AS_rate_infused_sum(cycle)= Prehospital_AS_rate_infused_sum(cycle-1) + sum(Prehospital_AS_rate_infused_dt(1:N));  
    Prehospital_CPD_rate_infused_sum(cycle)=Prehospital_CPD_rate_infused_sum(cycle-1)+ sum(Prehospital_CPD_rate_infused_dt(1:N)); 
    ER_CPD_rate_infused_sum(cycle)=ER_CPD_rate_infused_sum(cycle-1)+sum(ER_CPD_rate_infused_dt(1:N));
    OR_CPD_rate_infused_sum(cycle)=OR_CPD_rate_infused_sum(cycle-1)+sum(OR_CPD_rate_infused_dt(1:N));
    ER_AS_rate_infused_sum(cycle)=ER_AS_rate_infused_sum(cycle-1)+sum(ER_AS_rate_infused_dt(1:N)); 
    OR_AS_rate_infused_sum(cycle)=OR_AS_rate_infused_sum(cycle-1)+sum(OR_AS_rate_infused_dt(1:N)); 
end


% End of calculate "sum variables" for plotting ------------------------------------
% end_tracksum_module(cycle) = toc ;


% ------------------------------------------------------------
% --- Save Pressure-Volume curves at specific cycles ------
% ------------------------------------------------------------
    % Save Pressure and Volume of heart cycles at defined time points
    % save 1 minute of heart cycles
    if (cycle >= BeforeBleed(1) && cycle < BeforeBleed(30)) || ...
       (cycle >= BeforeEMS(1) && cycle < BeforeEMS(30)) || ...
       (cycle >= BeforeED(1) && cycle < BeforeED(30)) || ...
       (cycle >= BeforeOR(1) && cycle < BeforeOR(30)) || ...
       (cycle >= BeforeHemostasis(1) && cycle < BeforeHemostasis(30)) || ...
       (cycle >= AtRecovery(1) && cycle < AtRecovery(30))
        
        % index of 1 to 500, 501 to 1000, etc.
        PVQ_time_index = PVQ_time_index+1 ;
        PVQ_time_index_N = ((PVQ_time_index-1)*N+1):(PVQ_time_index*N) ;
    
        % Volume
        LV_PVQ(1,PVQ_time_index_N) = Left_Ventricle(1,:);
        Aorta_PVQ(1,PVQ_time_index_N) = Vseg(1,:);
        % Pressure
        LV_PVQ(2,PVQ_time_index_N) = Left_Ventricle(2,:);
        Aorta_PVQ(2,PVQ_time_index_N) = Pseg(1,:);
        % Flow
        LV_PVQ(3,PVQ_time_index_N) = Left_Ventricle(3,:);
        Aorta_PVQ(3,PVQ_time_index_N) = Qseg(1,:);
    end
% ------------------------------------------------------------
% --- Save Pressure-Volume curves at specific cycles ------
% ------------------------------------------------------------


% ------------------------------------------------
% ------------------------------------------------
%% ----- Start the cyclic_condition.m module -------
% ------------------------------------------------
% ------------------------------------------------

% --------------------
% ----- Cardiac Module Variables -----------
% --------------------
Enor_cycle(1,:) = Enor_cycle(N,:) ;

% Reset V,P,Q of Position N to Position 1
Left_Ventricle(:,1) = Left_Ventricle(:,N) ;
Right_Ventricle(:,1) = Right_Ventricle(:,N) ;
Left_Atrium(:,1) = Left_Atrium(:,N) ;
Right_Atrium(:,1) = Right_Atrium(:,N) ;
Left_Ventricle(:,2:N)=0;
Right_Ventricle(:,2:N)= 0;
Left_Atrium(:,2:N)=0;
Right_Atrium(:,2:N)=0;

% Resistances of Aortic Branches, Pulm segments, Vein
R_brnch_art(1,1:N_branch) = R_brnch_art(N,1:N_branch) ; 
R_brnch_art(2:N,1:N_branch) = 0 ;
R_brnch_vein(1,1:N_branch) = R_brnch_vein(N,1:N_branch) ; 
R_brnch_vein(2:N,1:N_branch) = 0 ;
R_pulm(1,1:N_pulm) = R_pulm(N,1:N_pulm) ; 
R_pulm(2:N,1:N_pulm) = 0 ;

%Volume, Pressure, Flow of aortic segments 
Vseg(:,1)=Vseg(:,N); 
Vseg(:,2:N)=0;
Pseg(:,1)=Pseg(:,N); 
Pseg(:,2:N)=0;
Qseg(:,1)=Qseg(:,N); 
Qseg(:,2:N)=0;

%Volume, Pressure, Flow of aortic branches 
Vbnch(:,1)=Vbnch(:,N); 
Vbnch(:,2:N)=0;
Pbnch(:,1)=Pbnch(:,N); 
Pbnch(:,2:N)=0;
Qbnch_inp(:,1)=Qbnch_inp(:,N); 
Qbnch_inp(:,2:N)=0;
Qbnch_out(:,1)=Qbnch_out(:,N); 
Qbnch_out(:,2:N)=0;

%Volume, Pressure, Flow of venous segment  
Vvein(1)=Vvein(N); 
Vvein(2:N)=0;
Pvein(1)=Pvein(N); 
Pvein(2:N)=0;
Qvein(1)=Qvein(N); 
Qvein(2:N)=0;

%Volume, Pressure, Flow of pulmonary segments
Vpulm(:,1)=Vpulm(:,N); 
Vpulm(:,2:N)=0;
Ppulm(:,1)=Ppulm(:,N); 
Ppulm(:,2:N)=0;
Qpulm(:,1)=Qpulm(:,N); 
Qpulm(:,2:N)=0;

Ra(1,:)=Ra(N,:); 
Ra(2:N,:)=0;

La(1,:)=La(N,:); 
La(2:N,:)=0;

Qpulm_venous_cycle_ttime(1) = Qpulm_venous_cycle_ttime(N);
Qpulm_venous_cycle_ttime(2:N)=0;
Pdia(1,:)=Pdia(N,:); 
Pdia(2:N,:)=0;
P_systole(1,:)=P_systole(N,:); 
P_systole(2:N,:)=0;
P_chamber(1,:)=P_chamber(N,:); 
P_chamber(2:N,:)=0;

tn(1,:) = tn(N,:);

% --------------------
% ----- Cardiac Module Variables -----------
% --------------------

J_bleed(1)=J_bleed(N); 
J_bleed(2:N)=0;
Vpl(1)=Vpl(N); 
Vpl(2:N)=0;
V_I(1)=V_I(N); 
V_I(2:N)=0;

Volume_capillary(1)=Volume_capillary(N); 
Volume_capillary(2:N)=0;

% Starling equation variables for filtration across capillary ----------
NFR(1)=NFR(N); 
NFR(2:N)=0;
Pprot_pl(1)=Pprot_pl(N); 
Pprot_pl(2:N)=0;
Pprot_I(1)=Pprot_I(N); 
Pprot_I(2:N)=0;

J_res(1)=J_res(N); 
J_res(2:N)=0;

ISF_P(1)=ISF_P(N); 
ISF_P(2:N)=0;
Q_ISF(1)=Q_ISF(N); 
Q_ISF(2:N)=0;
Average_fluid_flux_perCapLength_JvC(1)=Average_fluid_flux_perCapLength_JvC(N);
Average_fluid_flux_perCapLength_JvC(2:N)=0;

Total_blood_loss(1)=Total_blood_loss(N); 
Total_blood_loss(2:N)=0;

Total_vol_transfused_sum(cycle) = Total_vol_transfused(N);
Total_vol_transfused(1) = Total_vol_transfused(N); 
Total_vol_transfused(2:N) = 0;

Crystalloid_infusion_rate_dt(1:N)=0;
Crystalloid_infusion_rate_dt(1)=Crystalloid_infusion_rate_dt(N); 
Crystalloid_infusion_rate_dt(2:N)=0;

RBC_transfusion_rate_dt(1:N)=0;
Plasma_transfusion_rate_dt(1:N)=0;
Platelet_transfusion_rate_dt(1:N)=0;

CPD_rate_calculator_infused_dt(1:N)=0;
AS_rate_calculator_infused_dt(1:N)=0;

TBW(1)=TBW(N); TBW(2:N)=0;
Total_inert_fluid_transfused(1:N)=0;

RBCF_loss(1)=RBCF_loss(N); 
RBCF_loss(2:N)=0;
RBCF(1)=RBCF(N); 
RBCF(2:N)=0;
RBCF_Osmoles(1)=RBCF_Osmoles(N); 
RBCF_Osmoles(2:N)=0;
RBCF_Osmolarity(1)=RBCF_Osmolarity(N); 
RBCF_Osmolarity(2:N)=0;

Hb_pool(1)=Hb_pool(N); 
Hb_pool(2:N)=0;
Hb_level(1)=Hb_level(N); 
Hb_level(2:N)=0;
Hb_loss(1)=Hb_loss(N); 
Hb_loss(2:N)=0;
Hb_gain_dt(1) = Hb_gain_dt(N) ; 
Hb_gain_dt(2:N)=0;
Hct_dt(1) = Hct_dt(N) ; 
Hct_dt(2:N)=0;

Colloid_loss_rate(1)=Colloid_loss_rate(N); 
Colloid_loss_rate(2:N)=0;
Colloid_compartment(1)=Colloid_compartment(N); 
Colloid_compartment(2:N)=0;

Plasma_loss_rate(1)=Plasma_loss_rate(N); 
Plasma_loss_rate(2:N)=0;
Plasma_compartment(1)=Plasma_compartment(N); 
Plasma_compartment(2:N)=0;
Plasma_Dextrose_Osmoles(1)=Plasma_Dextrose_Osmoles(N); 
Plasma_Dextrose_Osmoles(2:N)=0;
Plasma_Osmoles(1)=Plasma_Osmoles(N); 
Plasma_Osmoles(2:N)=0;
Plasma_Osmolarity(1)=Plasma_Osmolarity(N); 
Plasma_Osmolarity(2:N)=0;
Plasma_dilution_percent_dt(1)=Plasma_dilution_percent_dt(N); 
Plasma_dilution_percent_dt(2:N)=0;
PT_dilution_curve_dt(1)=PT_dilution_curve_dt(N); 
PT_dilution_curve_dt(2:N)=0;
INR(1)=INR(N); 
INR(2:N)=0;

Plasma_Dextrose_Osmoles_Metabolized_dt(1) = Plasma_Dextrose_Osmoles_Metabolized_dt(N) ; 
Plasma_Dextrose_Osmoles_Metabolized_dt(2:N)=0;
Osmoles_difference(1)=Osmoles_difference(N); 
Osmoles_difference(2:N)=0;
Osmoles_change(1)=Osmoles_change(N); 
Osmoles_change(2:N)=0;

ISF_Osmoles(1)=ISF_Osmoles(N); 
ISF_Osmoles(2:N)=0;
ISF_Osmolarity(1)=ISF_Osmolarity(N); 
ISF_Osmolarity(2:N)=0;

NRBCF_Osmoles(1)=NRBCF_Osmoles(N); 
NRBCF_Osmoles(2:N)=0;
NRBCF(1) = NRBCF(N); 
NRBCF(2:N)=0;
NRBCF_Osmolarity(1)=NRBCF_Osmolarity(N); 
NRBCF_Osmolarity(2:N)=0;

ECF(1)=ECF(N); ECF(2:N)=0;
ECF_Osmoles(1)=ECF_Osmoles(N); ECF_Osmoles(2:N)=0;
ECF_Osmolarity(1)=ECF_Osmolarity(N); 
ECF_Osmolarity(2:N)=0;

Calculated_blood_volume(1)=Calculated_blood_volume(N); 
Calculated_blood_volume(2:N)=0;

Fibrinogen_gain_dt(1)=Fibrinogen_gain_dt(N); 
Fibrinogen_gain_dt(2:N)=0;
Fibrinogen_loss(1)=Fibrinogen_loss(N);
Fibrinogen_loss(2:N)=0;
Fibrinogen_dilution_volume(1)=Fibrinogen_dilution_volume(N); 
Fibrinogen_dilution_volume(2:N)=0;
Fibrinogen_level(1)=Fibrinogen_level(N); 
Fibrinogen_level(2:N)=0;
Fibrinogen_pool(1)=Fibrinogen_pool(N);
Fibrinogen_pool(2:N)=0;
Fibrinogen_loss_CONSUMPTION_dt(1)=Fibrinogen_loss_CONSUMPTION_dt(N);
Fibrinogen_loss_CONSUMPTION_dt(2:N)=0;

Platelets_gain(1)=Platelets_gain(N); 
Platelets_gain(2:N)=0;
Platelets_loss(1)=Platelets_loss(N); 
Platelets_loss(2:N)=0;
Platelets_pool(1)=Platelets_pool(N); 
Platelets_pool(2:N)=0;
Uncorrected_platelets_count(1)=Uncorrected_platelets_count(N); 
Uncorrected_platelets_count(2:N)=0;

Prehospital_AS_rate_infused_dt(1:N)=0 ;  
Prehospital_CPD_rate_infused_dt(1:N)=0 ; 
ER_CPD_rate_infused_dt(1:N)=0 ; 
OR_CPD_rate_infused_dt(1:N)=0 ; 
ER_AS_rate_infused_dt(1:N)=0 ; 
OR_AS_rate_infused_dt(1:N)=0 ; 

PO2_avg(1)=PO2_avg(N);
PO2_consumption_avg(1) = PO2_consumption_avg(N);
cap_press_VenousEnd(1)=cap_press_VenousEnd(N);
PO2_cell_sum(1:t_elem)=0;

Pbnch_tot(1)=Pbnch_tot(N);


C_I_body(1:2) = C_I_body(N); 
C_I_body(3:N) = 0; 
Cpl_body(1:2) = Cpl_body(N); 
Cpl_body(3:N) = 0; 
Total_blood_protein(1) = Total_blood_protein(N);
Total_blood_protein(2:N) = 0;

K_t_tot_dt(1)=K_t_tot_dt(N);
K_t_tot_dt(2:N)=0;


% end_cyclicvariable_module(cycle) = toc ;

% ------------------------------------------------------------
% ------------------------------------------------------------
%% Monitor Cardiac Index and Errors in simulation
% Cardiac Index, Fluid Overload (MUSE score) ---------
% ------------------------------------------------------------
% ------------------------------------------------------------


% -----------------------------------------
% -------- Cardiac Index Module --------------
% ----------------------------------------------

% We are taking the average Cardiac Index over the past 1 minute. Patients
% with CI <1.5 have increased mortality but we are taking an average to
% account for random fluctuations in CI during the simulation
if cycle >= equilibrationC
    Avg_CardiacIndex(cycle)= mean(CardiacIndex(cycle-sectomin:cycle)) ;
    % mean(sum(CardiacIndex(cycle-2:cycle))',2)

    if Avg_CardiacIndex(cycle) < 1.5 % uncomment for final run
        % if CardiacIndex(cycle) < 2.0 % uncomment for final run
        % https://www.ncbi.nlm.nih.gov/books/NBK539905/
        % The normal cardiac index value should range between 2.5 and 4 L/min/m2. A value less than 2 should raise suspicion for cardiogenic shock, characterized by <2.2 L/min/m2 with support or <1.8 L/min/m2 without support.    
        PatientResult = 1 ;
        "The patient has expired"
        time_at_SimStop = cycle;
        break
    end
end

% -----------------------------------------
% -------- Cardiac Index Module --------------
% -----------------------------------------


% -----------------------------------------
% -------- Fluid Overload Module --------------
% -----------------------------------------

% https://bmcnephrol.biomedcentral.com/articles/10.1186/s12882-016-0323-6
% https://karger.com/books/book/2698/chapter-abstract/5767081/Fluid-Overload-as-a-Biomarker-of-Heart-Failure-and?redirectedFrom=fulltext
% Percentage of fluid overload adjusted for body weight: cumulative fluid balance that is expressed as a percent. 
% A cutoff of ≥10 % has been associated with increased mortality. Fluid overload percentage can be calculated using the following formula [19]:
% FluidOverload = (total_fluid_in - total_fluid_out) / admission_body_weight
FluidOverload(cycle) = 100 * ( ( (Total_vol_transfused_sum(cycle)/LtomL) - (Total_blood_loss_sum(cycle)/LtomL) ) / weight );


if cycle >= equilibrationC
    % percent_SBP_Start(cycle) = (SBP(cycle))/(SBP(equilibrationC)) * 100;
    percent_SBP_Start(cycle) = (SBP_binned_record(cycle))/(SBP(equilibrationC)) * 100;
end

if FluidOverload(cycle) > 10 || percent_SBP_Start(cycle) > 150 % uncomment for final run
    PatientResult = 2 ;
    % "The patient is volume overloaded";
    time_at_SimStop = cycle;
    break
end

if Plasma_compartment_avg(cycle) <=0 % uncomment for final run
    PatientResult = 4 ;
    % "Third Spacing";
    time_at_SimStop = cycle;
    break
end


% -----------------------------------------
% -------- Fluid Overload Module --------------
% -----------------------------------------

% end_1cycle(cycle) = toc ;


% -----------------------------------------
% -------- "Death by Consumption/Bleeding" --------------
% -----------------------------------------


% https://pmc.ncbi.nlm.nih.gov/articles/PMC9505011/pdf/jcm-11-05279.pdf
% The Limits of Acute Anemia
% Tina Tomic Mahecic et al 2022; 
% It is now known from many animal
% experiments that the lowest physiological short-term limit of acute anemia is about 3 g/dL,
% depending on the physiological compensation reserve and the clinical situation [7–11].
% However, individual clinical case reports suggest that patients with significantly lower
% Hb values survived without long-term sequelae, with the lowest documented value being
% 0.7 g/dL 

% Hyperoxic Ventilation Reduces 6-Hour Mortality at the Critical Hemoglobin Concentration
% Meier, Jens, et al. 2004
% -> Crit intervals for Hgb = 3.1 to 3.5

% https://journals.lww.com/ccmjournal/fulltext/2006/05000/hyperoxic_ventilation_increases_the_tolerance_of.26.aspx
% Hyperoxic ventilation increases the tolerance of acute normovolemic anemia in anesthetized pigs
% Meier et al 2006
% -> Crit intervals for Hgb = 2.4 in anesthesized pigs

% Anemia tolerance during normo-, hypo-, and hypervolemia
% Malte Kromker, et al. 2017
% -> 18 pigs -> Hgb crit was the same in allgroups (2.3 g/dL, NS)

    % Hb_window_size = 10; 
    % Hb_rolling_sum = sum(Hb_level_avg(cycle-Hb_window_size:cycle));
    % % Compute moving average of SBP using rolling sum
    % Hb_rolling_sum = Hb_rolling_sum + Hb_level_avg(cycle) - Hb_level_avg(cycle - Hb_window_size);  % Update sum
    % AverageSBP_binned = rolling_sum / Hb_window_size;  % Compute the moving average
    % SBP_binned_record(cycle)=AverageSBP_binned;
    % 
if cycle >= equilibrationC
    if cycle == Hgb_cumsum_window
        Rolling_sum_Hgb = sum(Hb_level_avg(cycle-Hgb_cumsum_window+1:cycle));
    else
        Rolling_sum_Hgb = Rolling_sum_Hgb + Hb_level_avg(cycle) - Hb_level_avg(cycle-Hgb_cumsum_window);
    end
    
    Rolling_avg_Hgb(cycle) = Rolling_sum_Hgb / Hgb_cumsum_window;

    if Rolling_avg_Hgb(cycle) < Hgb_crit
        PatientResult = 3;
        "The patient has expired due to low Hgb"
        time_at_SimStop = cycle;
        break
    end
end


% -----------------------------------------
% -------- "Death by Consumption/Bleeding" --------------
% -----------------------------------------

% ------------------------------------------------------------
% --- Monitor Cardiac Index and Errors in simulation ------
% ------------------------------------------------------------

%  ------ uncomment for: ---------
% catch % end of try/catch
%      PatientResult = 5 ;
%      cycle = cycle-1; % Set cycle = cycle-1 -> that way when you break to complete the simulation you still save "end of sim" variable
%      time_at_SimStop = cycle;
%      break
%  end
%  ------ uncomment for: ---------


end

"The simulation has completed"

time_at_SimStop = cycle;

% Remove any extra index in variables
HR = HR(1:duration);
Venous_PO2 = Venous_PO2(1:duration) ;
Arterial_PO2 = Arterial_PO2(1:duration) ;

% If patient expires set the values for the rest of the Sim to be last recorded value
Oxygen_debt(time_at_SimStop:end) = Oxygen_debt(time_at_SimStop);
O2_deficit(time_at_SimStop:end) = O2_deficit(time_at_SimStop);


% -----------------------------------------------------------
% -----------------------------------------------------------
%% Record Final Variables and Min/Max Values
% Save Variables and min/max values -------------------------
% -----------------------------------------------------------
% -----------------------------------------------------------

% Record the number of blood products given
number_of_rbc = 0 ;
number_of_plasma = 0 ;
number_of_platelet = 0 ;
number_of_wb = 0 ;
number_of_crystalloid = 0 ;

BloodProduct_Vector(1:duration,1:4) = 0 ;
Crystalloid_Vector(1:duration) =0 ;

for q = phaseOne:duration
    if pulse_blood_expanded(q-1,1) == 0 && pulse_blood_expanded(q,1) == 1 && rbcprodnum(1,q) > 0
        number_of_rbc = number_of_rbc+1 ;
        BloodProduct_Vector(q,1) = 1 ;
    end
    if pulse_blood_expanded(q-1,2) == 0 && pulse_blood_expanded(q,2) == 1 && plasprodnum(1,q) > 0
        number_of_plasma = number_of_plasma+1 ;
        BloodProduct_Vector(q,2) = 1 ;
    end
    if pulse_blood_expanded(q-1,3) == 0 && pulse_blood_expanded(q,3) == 1 && pltprodnum(1,q) > 0
        number_of_platelet = number_of_platelet+1 ;
        BloodProduct_Vector(q,3) = 1 ;
    end
    if pulse_blood_expanded(q-1,4) == 0 && pulse_blood_expanded(q,4) == 1 && wbprodnum(1,q) > 0
        number_of_wb = number_of_wb+1 ;
        BloodProduct_Vector(q,4) = 1 ;
    end
    if give_crystalloid(q-1) == 0 && give_crystalloid(q) == 1
        number_of_crystalloid = number_of_crystalloid+1 ;
        Crystalloid_Vector(q) = 1 ;
    end
end

% If the patient expires, then they are not receiving anymore blood
% products (even if initially defined as having Blood Products)
if PatientResult == 1
    BloodProduct_Vector(time_at_SimStop:duration,:)=0;
end

%  In R script:
% End of Simulation Results:

  end_of_sim_SBP = SBP(cycle) ;
  end_of_sim_hb = Hb_level_avg(cycle) ;
  end_of_sim_inr = INR_avg(cycle) ;
  % end_of_sim_fib = Fibrinogen_level_avg(cycle)*100 ;
  end_of_sim_fib = Fibrinogen_level_avg(cycle) ;
  end_of_sim_plt = Adjusted_platelet_count_avg(cycle) ;
  end_of_sim_plasma = Plasma_compartment_avg(cycle) ;
  end_of_sim_pv = Vpl_avg(cycle) ;
  end_of_sim_isf = V_I_avg(cycle) ;
  end_of_sim_lactate = tissue_lactate(cycle-O2ModuleFrequency);

 % Add average oxygen pressure (tissue)
  end_of_sim_tissO2 = Ox_deliv_perkg(cycle);
  time_O2_debt = round( sum(Oxygen_debt(equilibrationC:cycle)>0) / sectomin , 2); % round to 2 decimal pts
 % end_of_sim_pulmO2 = ;


% Maximum and mimumum hemostatic levels
  min_hb = min(Hb_level_avg(equilibrationC:cycle)) ;
  max_inr = max(INR_avg(equilibrationC:cycle)) ;
  min_fib = min(100*Fibrinogen_level_avg(equilibrationC:cycle)) ;
  min_plt = min(Adjusted_platelet_count_avg(equilibrationC:cycle)) ;
  max_lactate = max(tissue_lactate(equilibrationC:cycle));


% Time in subhemostatic range
crit_INR_range = 2.0;
crit_plt_range = 50000;
crit_Fib_range = 1.5;
crit_Hb_range = 8.0;

crit_int_plt = ( sum(Adjusted_platelet_count_avg(equilibrationC:cycle)< crit_plt_range) ) / sectomin;
crit_int_inr = ( sum(INR_avg(equilibrationC:cycle)> crit_INR_range) ) / sectomin;
crit_int_hb = ( sum(Hb_level_avg(equilibrationC:cycle)< crit_Hb_range) ) / sectomin;
crit_int_fib = ( sum(Fibrinogen_level_avg(equilibrationC:cycle)< crit_Fib_range) ) / sectomin;
total_crit_int = ( sum( Adjusted_platelet_count_avg(equilibrationC:cycle)< crit_plt_range | INR_avg(equilibrationC:cycle)> crit_INR_range | Hb_level_avg(equilibrationC:cycle)< crit_Hb_range | Fibrinogen_level_avg(equilibrationC:cycle)< crit_Fib_range ) ) / sectomin;

% Time in each shockindex
  shckgrp1 = ( sum(shockindex(equilibrationC:cycle)<0.6) ) / sectomin;
  shckgrp2 = ( sum(shockindex(equilibrationC:cycle)>=0.6 & shockindex(equilibrationC:cycle)<1.0 ) ) / sectomin;
  shckgrp3 = ( sum(shockindex(equilibrationC:cycle)>=1.0 & shockindex(equilibrationC:cycle)<1.4) ) / sectomin;
  shckgrp4 = ( sum(shockindex(equilibrationC:cycle)>=1.4) ) / sectomin;

  time_voloverload = ( sum(percentbloodloss(equilibrationC:cycle)<=0) ) / sectomin;
  time_ATLS1 = ( sum(percentbloodloss(equilibrationC:cycle)>0.0 & percentbloodloss(equilibrationC:cycle)<15.0) ) / sectomin;
  time_ATLS2 = ( sum(percentbloodloss(equilibrationC:cycle)>=15 & percentbloodloss(equilibrationC:cycle)<30.0) ) / sectomin;
  time_ATLS3 = ( sum(percentbloodloss(equilibrationC:cycle)>=30 & percentbloodloss(equilibrationC:cycle)<40.0) ) / sectomin;
  time_ATLS4 = ( sum(percentbloodloss(equilibrationC:cycle)>40.0) ) / sectomin;

 % Track Cardiac Output per Minute
 CO_minavg(1:MinuteTime)=0;
 for j=1:MinuteTime
    CO_index = (sectomin*COmin_tmp(j));
    CO_minavg(j)= mean(CO((CO_index-sectomin+1):CO_index)/sectomin) ;
 end

Hgb_StartFinalAvg = Hb_level_avg(equilibrationC) + Hb_level_avg(cycle) / 2 ;
AllowedBloodLoss = ( Calculated_blood_volume_avg(equilibrationC) * Hb_level_avg(equilibrationC) - Hb_level_avg(cycle) ) / Hgb_StartFinalAvg ;

change_in_PV = Vpl_avg(cycle) - Vpl_avg(equilibrationC-5) ;
change_in_ISF = V_I_avg(cycle) - V_I_avg(equilibrationC-5) ; 

% -----------------------------------------------------------
% -----------------------------------------------------------
% ----- Record Final Variables and Min/Max Values -----------
% -----------------------------------------------------------
% -----------------------------------------------------------

% -----------------------------------------------------------
% update start params to include initial bleeding rate
% -----------------------------------------------------------

% start_params(15) = J_bleed_initial ; % index 15
% start_params(17) = HR(equilibrationC) ; % index 17

% start_params = [PtAge, ptsex, weight, height, BodySurfaceArea, BMI, ... % index 1-6
%     Hct(1), Fibrinogen_level(1), INR(1), Adjusted_platelet_count(1), ...% index 7-10
%     TIC_onoff, FibrinoConsump_factor, PlasConsump_factor, PltConsump_factor, RBCF_Consump_factor, ... % index 11-15
%     J_bleed_initial, HR_resting, HR(equilibrationC), ATLS_class, ... % index 16-19
%     LVEDVol, LAVol, RAVol, RVEDD, RVE_Area, RV_vol, ... % index 20-25
%     HiddenBleed(HiddenBleedDuration(1)), Emax(1), lactate_clearance ... % index 26-28
%     ] ; 

% ------------------------------------------------------------
% ------------------------------------------------------------
% ------- Save variables to Load into Plotting Script --------
% ------------------------------------------------------------
% ------------------------------------------------------------

% ResusPlan defined at line ~590 depending as Resus_WB, Resus_CCT, or
 ptnumber_string=num2str(pt_number);
 % ptnumber_string=num2str(pt_end);

 if Stochastic_HiddenBleed ==1
     HidBleed_str='hidbld_on';
 else
     HidBleed_str='hidbld_off';
 end

 if TIC_onoff ==1
     TIC_str='_TIC_on_';
 else
     TIC_str='_TIC_off_';
 end
 
 % if Stoch_Endothel_onoff == 1
 %     EoT_str='_EoT_on';
 % else
 %     EoT_str='_EoT_off';
 % end

 if ResusPlan == 'ResusGDT'
    if GDT_WB_CCT_preED == 0
        GDT_WBCCT_str_pre='_CCT-Pre_';
    else
        GDT_WBCCT_str_pre='_WB-Pre_';
    end

    if GDT_WB_CCT_postED == 0
        GDT_WBCCT_str_post='CCT-Post_';
    else
        GDT_WBCCT_str_post='WB-Post_';
    end

 else
     GDT_WBCCT_str_pre = '';
     GDT_WBCCT_str_post = '';
 end

 % PAMPer trial save name
if ResusPlan == 'ResusPAMPer'
    if ControlVsPlasma == 0
        PAMPersavename = 'Control';
    elseif ControlVsPlasma == 1
        PAMPersavename = 'Intervention';
    end
else
    PAMPersavename = '';
end

% -------------------------------------------------------------------
% -------------------------------------------------------------------
% ----------- Save Average variables recorded each "cycle" ----------
% -------------------------------------------------------------------
% -------------------------------------------------------------------

% Save just variables for ACLPS figures:
 filename = [ResusPlan, PAMPersavename, GDT_WBCCT_str_pre, GDT_WBCCT_str_post, ptnumber_string, TIC_str, HidBleed_str, '.mat'] ;
 filenamesave = strjoin(filename, '') ;
 fclose(fopen((fullfile(outputdirect, filenamesave)), 'w'));
 save(fullfile(outputdirect, filenamesave), ...
    'start_params', 'Time_params', 'PatientResult', 'rng_seed', ...
    'number_of_rbc', 'number_of_plasma', 'number_of_platelet', 'number_of_wb', 'BloodProduct_Vector', ...
    'end_of_sim_SBP', 'end_of_sim_hb', 'end_of_sim_inr', 'end_of_sim_fib', 'end_of_sim_plt', 'end_of_sim_plasma', 'end_of_sim_pv', 'end_of_sim_isf', 'end_of_sim_lactate', ...
    'min_hb', 'max_inr', 'min_fib', 'min_plt', 'max_lactate', ...
    'crit_int_plt', 'crit_int_inr', 'crit_int_hb', 'crit_int_fib', 'total_crit_int', ...
    'shckgrp1', 'shckgrp2', 'shckgrp3', 'shckgrp4', ...
    'change_in_PV', 'change_in_ISF', 'ThirdSpacing_Vol_sum', ...
    'time_voloverload', 'time_ATLS1', 'time_ATLS2', 'time_ATLS3', 'time_ATLS4', ...
    'BP_ender', ...
    'HR','SBP', 'MCHC', 'Hgb_StartFinalAvg', 'AllowedBloodLoss', ...
    'HiddenBleed', 'shockindex', 'PAMPer_Coagulopathy', ...
    'CardiacIndex', 'Avg_CardiacIndex', 'FluidOverload', 'CO', 'SV', 'CO_minavg', 'J_bleed_avg', ...
    'LV_PVQ', 'Aorta_PVQ', 'time_at_SimStop' ...
    )

 % Save just variables for O2 module figures:
 filename = [ResusPlan, PAMPersavename, GDT_WBCCT_str_pre, GDT_WBCCT_str_post, ptnumber_string, '_O2_module', TIC_str, HidBleed_str, '.mat'] ;
 filenamesave = strjoin(filename, '') ;
 fclose(fopen((fullfile(outputdirect, filenamesave)), 'w'));
 save(fullfile(outputdirect, filenamesave), ...
    'Ox_deliv', 'Ox_deliv_perkg', 'Ox_deliv_bleed', ...
    'Venous_PO2', 'Arterial_PO2', ...
    'time_O2_debt', 'O2_deficit','Oxygen_debt', 'tissue_lactate', 'lactate_generation', 'lactate_metabolism', ...
    'PO2_consumption_body_baseline', ...
    'tissue_O2_extraction_keytimepoints', 'O2_mod_time_index', ...
    ... % Tissue Module
    'tissue_Cylinder_O2', 'tissue_capillary_O2', 'tissue_o2_consumption', ...
    'Qb', ...
    'CapPress_Avg_cycle', 'SaO2_avg_Cycle', 'PO2_consumption_cycle', ...
    'PO2_avg_plot', 'PO2_FinalShellavg_plot', ...
    'PO2_consumption_body',  ...
    ... % Alveolar Module
    'alveolar_cylinder_O2', 'alveolar_capillary_O2', 'alveolar_o2_consumption',...
    'Qb_pulm', ... 
    'pulm_CapPress_Avg_cycle', 'pulm_SaO2_avg_Cycle', 'pulm_PO2_consmp_cycle',...
    'pulm_PO2_avg_plot', 'pulm_PO2_FinalShellavg_plot' ...
    )

filename_avg = [ResusPlan, PAMPersavename, GDT_WBCCT_str_pre, GDT_WBCCT_str_post, ptnumber_string, '_Tab_avg', TIC_str, HidBleed_str, '.mat'] ;
filenamesave_avg = strjoin(filename_avg, '') ;
fclose(fopen((fullfile(outputdirect, filenamesave_avg)), 'w'));
% fclose(fopen((fullfile(outputdirect, filenamesave)), 'w'));
 % save(fullfile(outputdirect, filenamesave), ...
save(fullfile(outputdirect, filenamesave_avg), ...
    'TBW_avg', 'TBW_Osmoles_avg', 'Osmolarity_avg', 'RBCF_loss_avg', 'RBCF_avg', 'RBCF_Osmoles_avg', ...
    'RBCF_Osmolarity_avg', 'NRBCF_avg', 'NRBCF_Osmoles_avg', 'NRBCF_Osmolarity_avg', ...
    'ECF_avg','ECF_Osmoles_avg','ECF_Osmolarity_avg',...
    'Vpl_avg', 'Plasma_Osmoles_avg', 'Plasma_Osmolarity_avg', ...
    'NFR_avg', 'Total_inert_fluid_transfused_mlsec', ...
    'Total_Crystalloid_Infused', 'Total_inert_fluid_transfused_sum', ...
    'Total_RBC_Infused', 'Total_Plas_Infused', 'Total_Plt_Infused', ...
    'ISF_avg', 'ISF_Osmoles_avg', 'ISF_Osmolarity_avg', ...
    'Plasma_Dextrose_Osmoles_avg', 'Total_blood_loss_avg', 'Total_vol_transfused_sum', ...
    'Hct', 'Hb_level_avg',  'INR_avg', 'Fibrinogen_level_avg', ...
    'Uncorrected_platelets_count_avg', 'Adjusted_platelet_count_avg', ...
    'J_bleed_avg', 'J_res_avg', 'J_lymph_avg', 'BloodVolumeLossIteration_avg', ...
    ... % above is "R script figure" below is additional "avg" variables
    'Hb_gain_dt_avg', 'Hb_pool_avg', 'Hb_loss_avg', ...
    'ISF_P_avg', 'J_lymph_at_capillary_avg', ...
    'Plasma_loss_rate_avg', 'Plasma_compartment_avg', 'Plasma_Dextrose_Osmoles_Metabolized_avg',...
    'Osmoles_difference_avg', 'Osmoles_change_avg', 'V_I_avg', ...
    'Pseg1_avg', 'Calculated_blood_volume_avg', ...
    'Ra_avg', 'La_avg', ...
    'CPD_infusion_rate_mlsec', 'AS_infusion_rate_mlsec', ...
    'Weight_prot_bld_avg', ...
    'Total_blood_loss_sum', 'RBCF_avg', ...
    'Colloid_compartment_avg','Cpl_avg','C_I_avg',...
    'Pprot_pl_avg','Pprot_I_avg','Plasma_dilution_percent_dt_avg','PT_dilution_curve_avg',...
    'Fibrinogen_gain_dt_avg','Fibrinogen_loss_avg','Fibrinogen_pool_avg', 'Fibrinogen_dilution_volume_avg', ...
    'Platelets_gain_avg','Platelets_loss_avg','Platelets_pool_avg',...
    'RBC_transfusion_rate', 'Plasma_transfusion_rate', 'Platelet_transfusion_rate', ...
    'pulse_blood_expanded', 'give_crystalloid', ...
    'Hemostatic_factor', ... 
    ... % Himeno variables ------
    'Cpl_avg', 'C_I_avg', ...
    'Total_blood_protein_sum', 'Total_blood_protein_lost', ...
    'Protein_fromRBC_sum', 'Protein_fromPlasma_sum', 'Protein_fromPlt_sum', ...
    'K_CapPerm_avg', 'Gp_track', 'AmntPlsFilt_track', ...
    'JqC_avg', 'JqLF_avg', ...
    ... % Coagulation Variables affecting bleeding
    'Platelet_binned_record', 'INR_binned_record', 'Fibrinogen_binned_record', ...
    'h_thr_record', 'f_Fg_record', 'g_Plt_record', 'H_comp_record', ...
    'Coag_mult_record' ...
    );

% filename_over_time = [ResusPlan, ptnumber_string, '_Tab_over_time.mat'] ;
% filenamesave_over_time = strjoin(filename_over_time, '') ;
% fclose(fopen((fullfile(outputdirect, filenamesave_over_time)), 'w'));
% % fclose(fopen((fullfile(outputdirect, filenamesave)), 'w'));
%  % save(fullfile(outputdirect, filenamesave), ...
% save(fullfile(outputdirect, filenamesave_over_time), ...
%     'TBW_over_time', 'TBW_Osmoles_over_time', 'Osmolarity_over_time', 'RBCF_loss_over_time', 'RBCF_over_time', 'RBCF_Osmoles_over_time',...
%     'RBCF_Osmolarity_over_time', 'NRBCF_over_time', 'NRBCF_Osmoles_over_time', 'NRBCF_Osmolarity_over_time', ...
%     'ECF_over_time','ECF_Osmoles_over_time','ECF_Osmolarity_over_time',...
%     'Vpl_over_time', 'Plasma_Osmoles_over_time', 'Plasma_Osmolarity_over_time', ...
%     'NFR_over_time', 'Total_inert_fluid_transfused_over_time', 'Crystalloid_infusion_rate_over_time', ...
%     'ISF_over_time', 'ISF_Osmoles_over_time', 'ISF_Osmolarity_over_time', ...
%     'Plasma_Dextrose_Osmoles_over_time', 'Total_blood_loss_over_time', ...
%     'Hct_over_time', 'Hb_level_over_time',  'INR_over_time', 'Fibrinogen_level_over_time', 'Adjusted_platelet_count_over_time', ...
%     'J_bleed_over_time', 'J_res_over_time', ...
%     ... % above is "R script figure" below is additional "avg" variables
%     'Hb_gain_dt_over_time', 'Hb_pool_over_time', 'Hb_loss_over_time', ...
%     'ISF_P_over_time', 'J_lymph_over_time', ...
%     'Plasma_loss_rate_over_time', 'Plasma_compartment_over_time', 'Plasma_Dextrose_Osmoles_Metabolized_over_time',...
%     'Osmoles_difference_over_time', 'Osmoles_change_over_time', 'V_I_over_time', ...
%     'Pseg1_over_time', 'Calculated_blood_volume_over_time', ...
%     'CPD_rate_calculator_infused_over_time', 'AS_rate_calculator_infused_over_time', ...
%     'Weight_prot_bld_over_time', ...
%     'Total_blood_loss_sum', 'RBCF_over_time', ...
%     'Colloid_compartment_over_time','Cpl_over_time','C_I_over_time',...
%     'Pprot_pl_over_time','Pprot_I_over_time','Plasma_dilution_percent_dt_over_time','PT_dilution_curve_over_time',...
%     'Fibrinogen_gain_dt_over_time','Fibrinogen_loss_over_time','Fibrinogen_pool_over_time', 'Fibrinogen_dilution_volume_over_time', ...
%     'Platelets_gain_over_time','Platelets_loss_over_time','Platelets_pool_over_time',...
%     'Uncorrected_platelets_count_over_time');


% ----------------------------------------------------------------
% ---- uncomment to save all variables (file size about ~3 Gb) ----
%  save(fullfile(outputdirect,[ResusPlan ptnumber_string]))
%  load(fullfile(outputdirect,[ResusPlan ptnumber_string]))
% ----------------------------------------------------------------


% timetoefinish = toc ; 

    % Add a reinitialization here to clear any time 1 variables that might
    % affect second run?


% ------------------------------------------------
% ------------------------------------------------
% Uncomment to run for loop of multiple patients
    end % End of for loop for multiple resuscitation strategies
    
    % ---------------------------------------------
    % comment out if not running multiple Variables -------
    % ---------------------------------------------    
end % of for loop for testing multiple variables -- MultiVariable --- (i.e. HidBleed on/off; ATLS 3/4; GDT WB/CCT)
    % ---------------------------------------------
    % comment out if not running GDT module -------
    % ---------------------------------------------

end % End of for loop of multiple patients

%  stophere 
% ------------------------------------------------
% ------------------------------------------------


% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
%%%----- END OF Single Submission Multiple Patients SCRIPT -------------------------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------

% -------------------------------------------------------------------------
% -------------------------------------------------------------------------
%%%----------------- END OF HPC_submission SCRIPT -------------------------
% -------------------------------------------------------------------------
% -------------------------------------------------------------------------

end

% stop



