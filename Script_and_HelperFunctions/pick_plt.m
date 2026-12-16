%function to randomly set platlet parameters
function platlets = pick_plt(x)

% Jansen and I realized that stochastic variation of rbc, plasma, and platelet volume
% is not coupled. And so its possible to have a donor with a super low Hct and super high plasma
% Each unit will come from a different donor, but all units are derived from a single WB unit
% So we are now working on generating one WB unit for each unit eventually
% transfused. Then from the WB we are calculating the RBC, plas, plt volumes

% --------------------------------------
% First calculate the variance of all 3 components of blood
% --------------------------------------
% Originally Jansen's sstochastic values from measuring units:
% wholeblood.wb_rbc = round(10.0*randn(1,1) + 204.3,1) ; % #normal distribution, mean = 204.3, sd=10.0
% wholeblood.wb_plasma = round( (19.9*randn(1,1) + 215.4) + (2.5*randn(1,1) + 69.3)) ; % #normal distribution, mean = 215.4, sd=19.9
% So variances:
% RBC: 10
% Plasma: 19.9
% Plt: 2.5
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
% Hct_donor=0.4;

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
% 6. Define final platelet unit values
% --------------------------------------

Final_plt_unit_vol = plt_volume_from_plasma_unit ;
Plt_vol_in_plt_unit = Final_plt_unit_vol - CPD_in_plt ;

  % platlets.plt_volume = round(2.5*randn(1,1) + 69.3) ; % #normal distribution, mean = 69.3, sd=2.5
  % platlets.plt_count = round(0.30*randn(1,1) + 0.99,1) ; % #normal distribution, mean = 0.99, sd=0.3
  % platlets.plt_cpd = 0.2*platlets.plt_volume ;
  % platlets.plt_volume = 0.8*platlets.plt_volume ;

  platlets.plt_volume = Final_plt_unit_vol ; % #normal distribution, mean = 69.3, sd=2.5
  platlets.plt_count = round(0.30*randn(1,1) + 0.99,1) ; % #normal distribution, mean = 0.99, sd=0.3
  platlets.plt_cpd = CPD_in_plt ;

  % per red cross:
  % https://www.redcrossblood.org/biomedical-services/blood-products-and-services/platelets.html
  % Each Platelet unit's total volume averages 305 ml and is suspended in platelet additive solution (65%) and plasma (35%).

  % PlasProtConcentrate_min=6 ; % from: Barrett KE, Brooks H, Boitano S, Barman SM. Ganong’s review of medical physiology. 23. New York: McGraw-Hill Medical; 2010
  % PlasProtConcentrate_max=8 ; % units of grams/dL
  % PlasProtConcentration = ( (PlasProtConcentrate_max-PlasProtConcentrate_min)*rand + PlasProtConcentrate_min ) ; % 7.3 grams per deciliter???? = 73mg/ml
  % PlasProt_grams = PlasProtConcentration * (0.35 * platlets.plt_volume) ;
  % platlets.protein_concentration = (PlasProt_grams) / (platlets.plt_cpd + platlets.plt_volume) ;

  PlasProtConcentrate_min=6 ; % from: Barrett KE, Brooks H, Boitano S, Barman SM. Ganong’s review of medical physiology. 23. New York: McGraw-Hill Medical; 2010
  PlasProtConcentrate_max=8 ; % units of g/dL
  PlasProtConcentration = ( (PlasProtConcentrate_max-PlasProtConcentrate_min)*rand + PlasProtConcentrate_min ) ; % 7.3 grams per deciliter???? = 73mg/ml
  Plasma_protein_dilution = PlasProtConcentration * (platlets.plt_volume / (platlets.plt_volume + platlets.plt_cpd))  ;
  
  platlets.protein_concentration = Plasma_protein_dilution ;

  platlets.productnumber=(x);


end