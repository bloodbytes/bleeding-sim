# bleeding-sim
A stochastic, physiology-based digital twin model of hemostasis and oxygenation in trauma resuscitation from _Vieni et. al_, 2026; A stochastic, physiology-based digital twin model of hemostasis and oxygenation in trauma resuscitation; doi: 10.21203/rs.3.rs-10273801/v1

# Table of Contents:
- Introduction
- Usage

## Introduction
This folder contains 1 directory. The directory "Script_and_HelperFunctions" contains the files that are necessary to run the simulation of a bleeding patient with resuscitation. Each file is labelled according to the figure that they are used to produce, with additional files that don't have a "FigX..." designation as additional helper functions needed to run each script. runner_lib.sh and Unix_WorkStation_Sub.sh are included as frameworks for running the simulation on a HPC system.

We believe this is all that is needed to run the script. Please reach out if there is a file that is accidentally missing. Upon final publication these scripts will be published to our github page for open access and included as an appendix.

## Usage
If you would like to run these scripts several changes need to be made depending on how you want to run the simulation. 

1. Line 66 & 8789: If you are running this in an HPC environment or in parallel, uncomment this line.

2. Line 68-71: If you would like to run a specific patient number please set the variable "pt_number" to the desired patient number.

3. Line 76: Change to the directory where you wish to save the .mat output data.

4. Line 79: If you are running serially (e.g. patient 1, THEN patient 2, THEN patient 3, etc.) change this accordingly to the number of patients you are running.

5. Line 100-118: Change the variable resusstrategy to the desired resuscitation strategy. 
	"Resus_Custom" - Override the resuscitation strategy based on the inputs provided in Step 7.
	"Resus_WB" - Give 6 units of WB if ATLS Class III or 18 WB if class IV (see line 1476-1504)
	"Resus_CCT" - Give 6 units of CCT if ATLS Class III or CCT WB if class IV (see line 1476-1504)
	"Resus_GDT" - Give 2 units of WB or RBC in the ED, then transition to GDT therapy
	"ResusPAMPer" - Run the simulation according to the conditions of the PAMPer trial.


6. *****Line 142 - 152****: Change depending on if you want:
	O2_module = 0 (O2_module is off) or O2_module = 1 (O2_module is on, but script is much slower)
	StochasticRun = 0 (deterministic patient), StochasticRun = 1 (randomized patient given by pt_number [see step 2]) 
	Too quickly see what the values of a deterministic patient are search the phrase "comment out to randomize"


7. Line 333 - 361: Change for the "Resus_Custom" module.
	Depending on your needs, change the number of WB vs. MTP packets given, the rate of transfusion, the amount of crystalloid, and the mL per unit. 
