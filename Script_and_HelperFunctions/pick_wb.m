% in matlab seems like you need to have one function per .m file
     % so I split the "Blood_products_pick_function.m" file into
     % 4 separate files to pick_rbc, pick_plasma, pick_plt, and pick_wb

%function to randomly set whole blood parameters
function wholeblood = pick_wb(x)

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

wholeblood.wb_rbc = RBC_vol_donor;
wholeblood.wb_plasma = Plas_vol_donor ;

PT_dilution_curve= [120,120,69.2,34.5,19.8,13.4,10.4];
Plasma_dilution_percent=[ 0,1.0,6.25,12.5,25,50,100] ;
Dilution = table(PT_dilution_curve, Plasma_dilution_percent,'VariableNames',{'PT_dilution_curve','Plasma_dilution_percent'}) ;

% --- original from Jansen -------
% wholeblood.wb_hb = round(3.4*randn(1,1) + 65.5,1) ; % #normal distribution, mean = 65.5, sd=3.4

DecimalToPercent = 100;
mLtodL = 100;

% from variation in Hct ----------
wholeblood.wb_hb = WB_donor_Vol * DecimalToPercent*(Hct_donor/3) * (1/mLtodL) ; % #normal distribution, mean = 65.5, sd=3.4
wholeblood.wb_cpd = 70 ;
wholeblood.wb_fibrinogen = round(0.47*randn(1,1) + 3.11,2) ; % #normal distribution, mean = 3.11, sd=0.47
wholeblood.wb_plt = max(0, round(0.30*randn(1,1) + 0.99,1)) ; % #normal distribution, mean = 0.99, sd=0.30
wholeblood.wb_inr = round(0.09*randn(1,1) + 1.11,1) ; % #normal distribution, mean = 1.11, sd=0.09
wholeblood.wb_pt = (wholeblood.wb_inr^(1/1.07))*10.8 ; 
 
% I added round in the imputation. I'm not sure
wholeblood.wb_Dilution = ( interp1(Dilution.Plasma_dilution_percent, Dilution.PT_dilution_curve, wholeblood.wb_pt, "linear") )/100 ;
wholeblood.productnumber=(x);

PlasProtConcentrate_min=6 ; % from: Barrett KE, Brooks H, Boitano S, Barman SM. Ganong’s review of medical physiology. 23. New York: McGraw-Hill Medical; 2010
PlasProtConcentrate_max=8 ; % units of grams/dL
PlasProtConcentration = ( (PlasProtConcentrate_max-PlasProtConcentrate_min)*rand + PlasProtConcentrate_min ) ; % 7.3 grams per deciliter???? = 73mg/ml  
Total_wb_protein_volume = wholeblood.wb_rbc + wholeblood.wb_plasma ;
ProteinDilution = PlasProtConcentration* (Total_wb_protein_volume / (Total_wb_protein_volume + wholeblood.wb_cpd));
wholeblood.protein_concentration = ProteinDilution ;

end