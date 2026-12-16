function [Y, Y_Cdt, g_L_R, g_d_u] = AdmittanceMatrixInitialization_d1( ...
    Y, Y_Cdt, ...
    r_capillary, axial_res, ...
    t_elem,capillary_segments,tissue_layers, ...
    R_up_capil, Cijt_tissue_capacitance, ...
    tissue_volume, radial_res, r_pos, c_seg_vol, ...
    PO2_t_D, PO2_t_solubility, secperbeat, N)

% This module is equivalent to Jamal's cap_g interface module
% For readability I think we will need this as a separate function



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

% t_vol_factor = alpha_t * Dt * delta_V^ij
t_vol_factor = PO2_t_D *PO2_t_solubility*t_seg_vol; % CV: in (cm^2/s) * (mLO2*mmHg)

% Casey annotated ------
% t_seg_vol = from 1:50 = volume of first tissue cylinder at each of the 50 capillary segments along the FIRST capillary
% PO2_t_D = tissue oxygen diffusion
% PO2_t_solubility = alpha_t tissue oxygen solubility
% t_vol_factor = amount of oxygen diffusing in a specific volume
% (cm2/s * mLO2/mL mmHg * ml? or cm^3?)


% for j = 1: tissue_layers
%    for i = 1+capillary_segments*(j-1): j*capillary_segments  % CV: from capilary segments 1 (j=1):500 (j=10, i = 50); 1:50 = tissue cylinder 1, 51:100 = tis. cylinder 2
%    Ri1jti(i) =  ((axial_res/2)^2) * ((1/t_vol_factor(i)));    %R_R(i) = (axial_res/2) ./ (PO2_t_D *(t_seg_vol(i)./axial_res));
%    end    
% end

%Electric Parameters
% computation of axial resistance
% CV: axial resistance along capillary ("R = right" and "L = left")
for j = 1: tissue_layers
   for i = 1+capillary_segments*(j-1): j*capillary_segments  % CV: from capilary segments 1 (j=1):500 (j=10, i = 50); 1:50 = tissue cylinder 1, 51:100 = tis. cylinder 2
   y_R(i) =  t_vol_factor(i)*(1/ (axial_res/2)^2);    %R_R(i) = (axial_res/2) ./ (PO2_t_D *(t_seg_vol(i)./axial_res));
   end    
end
R_R = 1./y_R;
R_L = R_R;

% Casey annotated ------
% y_R = amount oxygen diffusing in volume * (1/length of cap. subdivision/2)^2
% y_R = unit: (1/s)*(mLO2*mmHg)
% R_R = 1/admittance? = unit: (s)*(1/mLO2*mmHg)


%.---Radial resistances modified by considering tissue cells/different from
% CV: Radial resistance away from capillary ("dn = down" and "up = up")

 % for j = 1: tissue_layers
 %   for i = 1+capillary_segments*(j-1): j*capillary_segments
 %   Rijm1tj(i)=  ((radial_res/2)^2) * (1/t_vol_factor(i));                                 %R_dn(i) = rad_s_fac * log(r_center(i)./(r_center(i)-radial_res/2));
 %   Rijp1tj(i)=  ((radial_res/2)^2 + r_center(i)*(radial_res/2)) * (1/t_vol_factor(i));                                 %R_dn(i) = rad_s_fac * log(r_center(i)./(r_center(i)-radial_res/2));
 %   end    
 % end

 for j = 1: tissue_layers
   for i = 1+capillary_segments*(j-1): j*capillary_segments
   y_dn(i)= t_vol_factor(i) * (1/(radial_res/2)^2);                                 %R_dn(i) = rad_s_fac * log(r_center(i)./(r_center(i)-radial_res/2));
   y_up(i)= t_vol_factor(i) * (( 1/(radial_res/2)^2 )+( 1/(r_center(i)*(radial_res/2))));  %R_up(i) = rad_s_fac * log( (r_center(i)+(radial_res/2))./(r_center(i)) );
   end    
 end
 R_dn =1./y_dn;
 R_up =1./y_up;

%  for j = 1: tissue_layers
%    for i = 1+capillary_segments*(j-1): j*capillary_segments
% Ri_jm1(i) = 1/ ( t_vol_factor(i) * (1/(radial_res/2)^2) ); 
% Ri_jp1(i) = 1/ ( t_vol_factor(i) * (( 1/(radial_res/2)^2 )+( 1/(r_center(i)*(radial_res/2)))) ); 
%    end    
%  end



 % Casey annotated ------
% y_dn = amount oxygen diffusing in volume * (1/radial subdivision from cap to tissue/2)^2
% y_dn = unit: (1/s)*(mLO2*mmHg)
% R_dn(i) = rad_s_fac * log(r_center(i)./(r_center(i)-radial_res/2));
% CV: I have no idea what this comment from Jamal means.... Don't know rad_s_fac
% y_up = amount oxygen diffusing in volume * (1/radial subdivision from cap
% to tissue/2)^2 + 1/(centerpoint between 2 tis. cylinders * radial resolution)



% Computation of segment capacitance
for j = 1: tissue_layers
%  parfor (i = 1+capillary_segments*(j-1): j*capillary_segments,M)
  for i = 1+capillary_segments*(j-1): j*capillary_segments
   Cijt_tissue_capacitance(i) = PO2_t_solubility * t_seg_vol(i); % tissue capacitance
  end    
end

% Casey annotated ------
% t_cap = tissue capacitance = oxygen solubility * total volume
% "max" amount of oxygen a segment volume can "hold"
% unit of: mLO2/mL mmHg * cm^3
% PO2_t_solubility = alpha_t in paper -> tissue oxygen solubility


%Computing adjacent cells admittance
R_d_u(1:capillary_segments) = R_up_capil(1:capillary_segments);       


% R_up_capil = 1/g_cap -> g_cap is mass transfer (g_cap_total) along one "volume" slice of tissue from axial_res
% R_up_capil units of: nlO2e-1 * s* mmHg)
% --> R_d_u units: nlO2e-1 * s* mmHg

for j = 1: tissue_layers-1 % j = 1:9
  for i = 1+capillary_segments*(j-1): j*capillary_segments % CV: i=1 (j=1) to 450 (j=9*50)
   R_d_u(i+capillary_segments)=R_dn(i+capillary_segments)+R_up(i);
  end    
end

% CV: R_d_u(51:500) = Radial resistances down (51:500) + Radial resitance up (1:450)
% each block of "50" = one tissue cylinder
% so admittance for a cell = radial resitance of cell down + radial resistance up of cell before

g_d_u = 1./(R_d_u*1);

% CV:
% does g here mean admitance?? R_dn and R_up should be resistances (which were defined as 1/y_dn or up)
% So does that mean that the g_d_u here is equal to like a y_d_u??
% Confusing way to switch variables...
% units of g_d_u -> nlO2 * (1/(s* mmHg))
% 1/(R_dn(51) + R_up(1))
% 1/(resistance of tissue #2 "down" + tissue #1 "up")

for j = 1: tissue_layers % CV: 1:10
  for i = 1+capillary_segments*(j-1): j*capillary_segments-1 % CV: 1+50*(1-1) : 1*50 - 1 -> 1:49
   R_L_R(i)=R_R(i)+R_L(i+1); % CV: R_R(1)+R_L(2)
   % R_L_R(i)=R_R(i+1)+R_L(i); % CV: R_R(1)+R_L(2)
  end    
end

% CV:
% Same approach here, with axial ?admittance?
% Tissue layer 1:10 -> i = 1:49 per cylinder (not including pt @ i =50)
% R_L_R = sum of right resistance and left resistance of next capillary segment (i+1)
% Resitance right (1) + resistance left (pos. 2)
% R_R = unit?: (s)*(1/mLO2)*mmHg -> i think mmHg is notconnected to mlO2 based on mass transfer eq. paper

%i = 50,100,150
% R_R(50)+R_L(1)
for i = capillary_segments:capillary_segments:tissue_layers*capillary_segments
    R_L_R(i) =R_R(i)+R_L(i-capillary_segments+1);
end

% CV:
% i = 50 : by increments of 50 : 500
% Filling in R_L_R for i=50, 100, 150, etc.
% R_L_R = sum of right resistance (50) and left resistance of next tissue segment, @ pos. 1 (51, 101)

g_L_R= 1./(R_L_R*1);    
% g_L_R= 3*1./(R_L_R*1);    

% CV:
% does g here mean admitance?? 
% R_L_R is sum of resistances -> now we should be switching back to admitance?
% units of g_d_u -> nlO2 * (1/(s* mmHg))




% ----------------------------------------
% ----------------------------------------
% ---- Start Admittance matrix calculation module -------
% ----------------------------------------
% ----------------------------------------

% Y(1:t_elem,1:t_elem)=0;

%R = sparse(t_elem,t_elem);
%- no resistance with the tssue periphery
%corner values - first reference relative to the considerd cell

Y(1,1)= g_d_u(1)+ g_d_u(capillary_segments+1)+g_L_R(1)+g_L_R(capillary_segments);
Y(1,2)= - (g_L_R(1));
Y(1,1+capillary_segments)= - (g_d_u(capillary_segments+1));
Y(1,capillary_segments)=-(g_L_R(capillary_segments));

% CV: 
% Y is 500 by 500 matrix
% g_d_u & g_L_R should be admittance?? -> they are inverse of resistances
% Y(1,1)
% g_d_u(1) + g_d_u(51) -> g_d_u of tissue #1, pos. 1 + g_d_u tissue cylinder #2, pos. 1
% g_L_R(1)+g_L_R(51) -> g_L_R of tissue #1, pos. 1 + g_L_R tissue cylinder #2, pos. 1
% Y(1,2) = -g_L_R(1) -> admittance of L/R resistors? @ posit. 1
% Y(1,51) = - (g_d_u(51)) -> admittance of tissue 2, @ posit 1
% Y(1,50)=-(g_L_R(50)) -> admittance of L/R resistors @ tissue 2, post. 1? 

Y(capillary_segments,capillary_segments) = g_d_u(capillary_segments)+ g_d_u(2*capillary_segments)+g_L_R(capillary_segments-1)+g_L_R(capillary_segments);
Y(capillary_segments,capillary_segments-1) = -(g_L_R(capillary_segments-1));
Y(capillary_segments, 2*capillary_segments)= -(g_d_u(2*capillary_segments)) ;
Y(capillary_segments,1)=-(g_L_R(capillary_segments));
%Y(capillary_segments,capil)=  -(R_up_capil + R_dn(capillary_segments));% admittance in the the pressure of the capillary

% CV: 
% Y(50,50) = admittance down/up(50) + admittance down/up(100) + admittance Left/Right(49) + admittance left/right(50)
% Y(50,50) =  (admittance below + admittance above)?? + admit. tissue 1, last position + admit. tis 2, first position
% Y(50,49) = -(g_L_R(capillary_segments-1)); 
% CV: corner of tissue cyl. 1, pos 1
% Y(50,100)= -(g_d_u(2*capillary_segments)) ;
% CV: corner of tissue cyl. 2, pos 1
% Y(50,1)=-(g_L_R(capillary_segments));
% CV: corner of tissue cyl. 1, pos 1 w/ previous tissue??

Y(t_elem-capillary_segments+1,t_elem-capillary_segments+1)= g_L_R(t_elem-capillary_segments+1)+ g_d_u(t_elem-2*capillary_segments+1)+g_L_R(t_elem);
Y(t_elem-capillary_segments+1,t_elem-2*capillary_segments+1)= -(g_d_u(t_elem-2*capillary_segments+1));  
Y(t_elem-capillary_segments+1,t_elem-capillary_segments+2 )= - (g_L_R(t_elem-capillary_segments+1));
Y(t_elem-capillary_segments+1,t_elem)= - (g_L_R(t_elem));

% CV:
% t_elem = 500 -> total number of "elements" in admittance matrix?
% Y(451,451)= g_L_R(451)+ g_d_u(401)+g_L_R(500);
% Y(451,401)= -(g_d_u(401));
% Y(451,452)= -(g_L_R(451));
% Y(451,500)= - (g_L_R(500));


Y(t_elem-capillary_segments+1,t_elem-2*capillary_segments+1)= -(g_d_u(t_elem-2*capillary_segments+1));  
Y(t_elem-capillary_segments+1,t_elem-capillary_segments+2 )= - (g_L_R(t_elem-capillary_segments+1));
Y(t_elem-capillary_segments+1,t_elem)= - (g_L_R(t_elem));

%CV:
% Y(451,401) = -(g_d_u(401));  
% Y(451,401) -> admittance @ tissue #9, pos. 1 = g_d_u @ 401
% Y(451,452)= - (g_L_R(451));
% Y(451,452) -> admittance @ tissue #10, pos. 2 = g_L_R @ 451
% Y(451,500)= - (g_L_R(500));
% Y(451,500) -> admittance @ tissue #10, pos. 50 = g_L_R @ 500

Y(t_elem,t_elem) = (g_d_u(t_elem)+ g_L_R(t_elem-1)+g_L_R(t_elem));
Y(t_elem,t_elem-1) = -(g_L_R(t_elem-1));
Y(t_elem, t_elem - capillary_segments)=-(g_L_R(t_elem));
Y(t_elem,t_elem-capillary_segments+1)= - (g_d_u(t_elem));

%CV:
% Y(500,500) = (g_d_u(500)+ g_L_R(499)+g_L_R(500));
% Y(500,500) -> admittance @ tissue #10, pos. 50 = g_d_u @ 500 + g_L_R(499) + g_L_R(500)
% g_L_R(499) -> R_L_R(i)=R_R(i)+R_L(i+1);
% g_L_R(500) -> R_R(i)+R_L(i-capillary_segments+1);
% Y(500,499) = -(g_L_R(499));
% Y(500, 450)=-(g_L_R(500));
% Y(500,451)= - (g_d_u(500));
% g_d_u(500) -> R_d_u(i+capillary_segments)=R_dn(i+capillary_segments)+R_up(i)

% no corner first row

%2-49
for i = 2 : 1 :  capillary_segments -1 
     Y(i,i) = g_d_u(i)+ g_d_u(capillary_segments+i)+g_L_R(i-1)+g_L_R(i);%assumed R_direction are equal
     Y(i,i-1) = -(g_L_R(i-1));
     Y(i,i+1) = -(g_L_R(i));
     Y(i,i+capillary_segments) = -(g_d_u(capillary_segments+i));% attenzione :capillary relation
end 

% CV:
% i = 2:49
% Y(2,2) = g_d_u(2)+ g_d_u(52)+g_L_R(1)+g_L_R(2)
% admittance of current "location" (g_d_u(2)) + admittance of next tissue cyclinder
% + axial restance of "location" before g_L_R(1) + axial resistance of current "location"
% Y(2,1)
% Y(2,3) -> axial admittance = axial admittance of previous axial "location"
% Y(2,52) -> axial admittance of next tissue cylinder (2,52) =  radial admittance of next cylinder (2,52)


% no corner last row - 452-499
for i = (t_elem- capillary_segments + 2) : 1 :  t_elem  -1 
     Y(i,i) = (g_d_u(i)+g_L_R(i-1)+g_L_R(i));
     Y(i,i-1) = -(g_L_R(i-1));
     Y(i,i+1) = -(g_L_R(i));
     Y(i,i-capillary_segments) = -(g_d_u(i));
end

% CV:
% i = 452:499
% Repeat definitions for "last" tissue cylinder


% no corner first column - 51,101,151,...401
%-----------------------------------------------------------------
%----------------------------------------------------------------
for i = capillary_segments + 1 :  capillary_segments : t_elem - (2 * capillary_segments)+1  
     Y(i,i) = g_d_u(i)+ g_d_u(capillary_segments+i)+g_L_R(i)+g_L_R(i+capillary_segments-1);
     Y(i,i+1) = -(g_L_R(i));
     Y(i,i+capillary_segments) = -(g_d_u(capillary_segments+i));
     Y(i,i-capillary_segments) = -(g_d_u(i));
     Y(i,i+capillary_segments-1) = -(g_L_R(i+capillary_segments-1));
end
% no corner last column

% CV:
% i = 51 : by 50s : 401
% Y(51,51) = g_d_u(51)+ g_d_u(101)+g_L_R(51)+g_L_R(100);
% Y(51,51) -> radial admittance of 2nd tis. cylinder, 1st pos. + radial admittance of 3rd tis. cylinder, pos 1 +
% axial admittance of 2nd tis. cylinder, 1st pos. + axial admittance of 2nd tis. cylinder, pos 50
% Y(51,52) = -(g_L_R(51));
% Y(51,52) -> axial admittance of 2nd tis. cylinder, 1st pos.
% Y(51,101) = -(g_d_u(capillary_segments+i));
% Y(51,101) -> Admittance of 2nd cylinder, last position = radial admittance of 3rd tis. cylinder, 1st pos.
% Y(51,1) = -(g_d_u(51));
% Admittance of 2nd cylinder -> radial admitance tis cyl 2., pos. 1
% Y(51,100) = -(g_L_R(100));
% Admittance of 2nd cylinder -> axial admitance tis cyl 2., pos. 49

% 100, 150, 200, 450
for i = 2*capillary_segments :  capillary_segments : t_elem - capillary_segments 
     Y(i,i) = g_L_R(i) + g_d_u(capillary_segments+i)+g_L_R(i-1)+g_L_R(i);
     Y(i,i-1) = -(g_L_R(i-1));
     Y(i,i+capillary_segments) = -(g_d_u(capillary_segments+i));
     Y(i,i-capillary_segments+1) = -(g_L_R(i));
     Y(i,i-capillary_segments)=-(g_L_R(i));
end

% CV:
% i = 100 : incrememnts of 50 : 450
% Y(100,100) = g_L_R(100) + g_d_u(150)+g_L_R(99)+g_L_R(100);
% Y(100,99) = -(g_L_R(99));
% Y(100,150) = -(g_d_u(150));
% Y(100,51) = -(g_L_R(100));
% Y(100,50)=-(g_L_R(100));


% Central elements
for j = 1:1:tissue_layers-2 
    for i = 1+(1+j*capillary_segments):1: (j+1) * capillary_segments -1
      Y(i,i) =  g_d_u(i) + g_d_u(capillary_segments+i)+g_L_R(i-1)+ g_L_R(i);
      Y(i,i-1) = -(g_L_R(i-1));
      Y(i,i+1) = -(g_L_R(i));
      Y(i,i-capillary_segments)= -(g_d_u(i));
      Y(i,i+capillary_segments)= -(g_d_u(capillary_segments+i));
    end 
end
%Y=1.*Y;

%CV:
% j = 1: by incrememnts of 1 : 8
% i = 52 (j=1) : by increments of 1 : 99 (j=1)
% i = 402 (j=8) : by increments of 1 : 449 (j=8)

% Y(52,52) = g_d_u(52) + g_d_u(102) + g_L_R(51)+ g_L_R(52)
% Admittance = rad. admit cyl 2., pos 2. + rad admit cyl 3., pos.2 + 
% axial admit tis 2., pos 1 + axial admit tiss. 2, pos 2.
% Y(52,51) = -(g_L_R(51));
% Y(52,53) = -(g_L_R(52));
% Y(52,2)= -(g_d_u(52));
% Y(52,102)= -(g_d_u(102)); 

% Size_Y=size(Y) ;  % CV commented out. Not used anywhere I can tell
for j = 1:t_elem
%     parfor (i = 1:t_elem,M)
    for i = 1:t_elem
        % Y_Cdt(i,j) = ((1/t_cap(i))* SecPerBeatPerCycle(1)) .* Y(i,j);
        % Y_Cdt(i,j) = ((1/t_cap(i))* 7.5e-4) .* Y(i,j);
        Y_Cdt(i,j,1:N) = ((1/Cijt_tissue_capacitance(i))*secperbeat*(1/1000)) .* Y(i,j);
    end   
end


end % END OF FUNCTION
