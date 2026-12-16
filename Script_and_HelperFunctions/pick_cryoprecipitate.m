%function to randomly set plasma parameters
function cryo = pick_cryoprecipitate(x)


% Description of Cryo:
% https://www.redcrossblood.org/biomedical-services/blood-products-and-services/cryoprecipitate.html#:~:text=Each%20unit%20of%20Cryo%20contains,is%20refrozen%20within%20one%20hour.
% https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6125233/

% https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0290571#pone.0290571.s002
% Differences in coagulation-relevant parameters: Comparing cryoprecipitate and a human fibrinogen concentrate
% Stanford et al. 2023
% A typical bag of pooled cryoprecipitate from National Health Service Blood and Transplant (NHSBT) is prepared 
% from five single donations and contains >700 mg of fibrinogen (mean of 1596 mg) and >350 IU of FVIII (mean of 499 IU)
% in a typical volume of 100–300 mL (mean of 236 mL) 

% We don't know the standard deviation from this paper, but assuming a
% normal distribution -> ≈ 99.7% of values lie within ±3 standard deviations
% so if mean is 236 and 99.7% of samples have to fall within 100-300
% (difference of 200) then -> 200 / 6 = sd of ~33
% mu = 236;
% sigma = 33;
% low = 100;
% high = 300;
% cryo.volume = round(33*randn(1,1) + 236) ; 

% https://www.nature.com/articles/s41598-023-48759-1
% The fibrinogen concentration in concentrated FFP ranged from 4.2 to more than 9.0 g/L (n = 4), with a mean concentration of 7.2 g/L, which was significantly lower than that in cryoprecipitate units. 
% Table 2: doesn't provide a variance/standard deviation from Cryo -> but
% for ultrafiltered FFP: 716.9 ± 143.8

    % Volume (mL): 52.1 ± 3.4
    cryo.volume = round(3.4*randn(1,1) + 52.1) ; 
    % Fibrinogen (mg/dL)
    cryo.fibrinogen = round(143.8*randn(1,1) + 1596) ; % 2,266.78±167.15


  % --------------------------------------------------
  % --------------------------------------------------
  % Calculate Dilution:

  PT_dilution_curve= [120,120,69.2,34.5,19.8,13.4,10.4];
  Plasma_dilution_percent=[ 0,1.0,6.25,12.5,25,50,100] ;
  Dilution = table(PT_dilution_curve, Plasma_dilution_percent,'VariableNames',{'PT_dilution_curve','Plasma_dilution_percent'}) ;

% From the above paper (Table 2) PT in cryo is:
% PT: 13.7 ± 0.66

  cryo.pt = round(0.66*randn(1,1) + 13.7) ;
  % casey added round to Input dilution % I need to figure this out
  cryo.Dilution = ( interp1(Dilution.Plasma_dilution_percent, Dilution.PT_dilution_curve, cryo.pt, "linear") )/100 ; 
  % --------------------------------------------------
  
  cryo.productnumber=(x);

  % Albumin (g/dL): 3.6 ± 0.3
  % Osmotic pressure (mOsm/kg/H2O): 304.0 ± 19.1
  PlasProtConcentration = round(0.3*randn(1,1) + 3.6) ; 
  cryo.protein_concentration =PlasProtConcentration ;




% ------------- Cryo CPD calculation -----------------

% --------------------------------------
% First calculate the variance of all 3 components of blood
% --------------------------------------
TotalVol_variance=(10^2 + 19.9^2 + 2.5^2)^(1/2); % equal to 22.4
% Total volume: 500ml unit: 228 RBC + 272 plasma/platetlets

% Loop below ensures that the unit volume is greater than 450 ml (which is
% required by the FDA)
    while true
        WB_donor_Vol = round(TotalVol_variance*randn(1,1) + 500) ;
        % WB_donor_Vol = 500 ;
        if WB_donor_Vol > 450
            % "SuccessfulDonation" ;
            break
        end
    end

% --------------------------------------
% 2nd: Split total volume into RBC and plasma based on Hct reference range
% --------------------------------------
Hct_donor=0.043*randn(1,1) + 0.418;

RBC_vol_donor = WB_donor_Vol * Hct_donor;
Plas_vol_donor = WB_donor_Vol * (1-Hct_donor);

wb_rbc = RBC_vol_donor;
wb_plasma = Plas_vol_donor ;

wb_cpd = 70 ;

% --------------------------------------
% 3. Estimate Hct of red cell unit
% --------------------------------------

% based off of: Zuck et al, 1977, In vivo survival of red blood cells stored in modified CPD with adenine: report of a multi-institutional cooperative effort
% https://pubmed.ncbi.nlm.nih.gov/878003/
% Hct_unit = 0.75 ; % calculate the final hematocrit of unit
Hct_unit = 0.040*randn(1,1) + 0.75 ; % calculate the final hematocrit of unit

Total_RBC_vol = (wb_rbc / Hct_unit) ;
V_plas_plus_CPD = Total_RBC_vol - wb_rbc ;

CPD_in_RBC = 0.2 * V_plas_plus_CPD ;
Vplas_in_RBC = V_plas_plus_CPD - CPD_in_RBC ;
% --------------------------------------
% 4. Calculate volume of plasma
% --------------------------------------

PlasVol_in_plasma_unit = Plas_vol_donor - Vplas_in_RBC ;
CPD_remaining_for_plasma_unit = wb_cpd - CPD_in_RBC ;

plt_volume_from_plasma_unit = round(2.5*randn(1,1) + 69.3) ; % #normal distribution, mean = 69.3, sd=2.5
% plt_volume_from_plasma_unit = 69 ; % #normal distribution, mean = 69.3, sd=2.5

% --------------------------------------
% 5. Account for plasma and CPD lost to platelet unit
% --------------------------------------

% Final plasma volume after removing WB derived plts
Final_plasma_unit_vol = PlasVol_in_plasma_unit - plt_volume_from_plasma_unit ; 

% Assumed fractionation yield of 20%
CPD_in_plt = 0.2 * plt_volume_from_plasma_unit ; 

% Final CPD after accounting for CPD that is removed when making a plt unit
Final_CPD_plasma_unit = CPD_remaining_for_plasma_unit - CPD_in_plt ; 



% --------------------------------------
% 6. Calculate Percent CPD in plasma unit
% --------------------------------------
% We are assuming that the CPD thaws at the same rate and is not separable
% when cryo is collected

% Calculate Percent of CPD in plasma unit:
Percent_CPD_Plasma = Final_CPD_plasma_unit / Final_plasma_unit_vol ;
cryo.cpd = cryo.volume * Percent_CPD_Plasma  ; 




end
