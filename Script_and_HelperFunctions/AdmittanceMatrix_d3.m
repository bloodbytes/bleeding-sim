function Y_Cdt = AdmittanceMatrix_d3( ...
    r_capillary, axial_res, ...
    t_elem,capillary_segments,tissue_layers, ...
    Y, Y_Cdt, ...
    g_L_R, g_d_u, Cijt_tissue_capacitance, ...
    secperbeat, dt_02)

% This module is equivalent to Jamal's cap_g interface module
% For readability I think we will need this as a separate function

% Goal will be to save the Y_Cdt variable

% ----------------------------------------
% ----------------------------------------
% ---- Start Admittance matrix calculation module -------
% ----------------------------------------
% ----------------------------------------


% corner elements first row 
Y(1,1)=g_d_u(1)+ g_d_u(capillary_segments+1)+g_L_R(1)+g_L_R(capillary_segments);
% Y(1,1)= g_d_u(1)+g_L_R(1)+g_L_R(capillary_segments);
Y(1,2)= -(g_L_R(1));
Y(1,1+capillary_segments)= - (g_d_u(capillary_segments+1));
Y(1,capillary_segments)=-(g_L_R(capillary_segments));
    %Y(1,capil)=-(R_up_capil + R_dn(1));% attenzione solve problem index with the capillary

 % 50,50 | 50,49 | 50,100 | 50,1
Y(capillary_segments,capillary_segments) = g_d_u(capillary_segments)+ g_d_u(2*capillary_segments)+g_L_R(capillary_segments-1)+g_L_R(capillary_segments);
% Y(capillary_segments,capillary_segments) = g_d_u(capillary_segments)+g_L_R(capillary_segments-1)+g_L_R(capillary_segments);
Y(capillary_segments,capillary_segments-1) = -(g_L_R(capillary_segments-1));
Y(capillary_segments, 2*capillary_segments)= -(g_d_u(2*capillary_segments)) ;
Y(capillary_segments,1)=-(g_L_R(capillary_segments));

% 2-49
    % non corner elements first row
    for i = 2:1:capillary_segments-1 
        Y(i,i) = g_d_u(i)+ g_d_u(capillary_segments+i)+g_L_R(i-1)+g_L_R(i);%assumed R_direction are equal
        % Y(i,i) = g_d_u(i)+g_L_R(i-1)+g_L_R(i);%assumed R_direction are equal
        Y(i,i-1) = -(g_L_R(i-1));
        Y(i,i+1) = -(g_L_R(i));
        Y(i,i+capillary_segments) = -(g_d_u(capillary_segments+i));% attenzione :capillary relation
    end

%     for j = 1:capillary_segments
%         for i = 1:capillary_segments
%             % Y_Cdt(i,j) = ((1/t_cap(i))*SecPerBeatPerCycle(cycle)) .* Y(i,j);
%             Y_Cdt(i,j,t) = ((1/Cijt_tissue_capacitance(i))*secperbeat*(1/1000)) .* Y(i,j);
% %             Y_Cdt(i,j) = ((1/t_cap(i))*dt) .* Y(i,j);
%         end   
%     end

%451,401
Y(t_elem-capillary_segments+1,t_elem-2*capillary_segments+1)= -(g_d_u(t_elem-2*capillary_segments+1));  
%451,452
Y(t_elem-capillary_segments+1,t_elem-capillary_segments+2 )= - (g_L_R(t_elem-capillary_segments+1));
%451,500
Y(t_elem-capillary_segments+1,t_elem)= - (g_L_R(t_elem));

%500,500
Y(t_elem,t_elem) = (g_d_u(t_elem)+ g_L_R(t_elem-1)+g_L_R(t_elem));
% 500, 499
Y(t_elem,t_elem-1) = -(g_L_R(t_elem-1));
% 500, 450
Y(t_elem, t_elem - capillary_segments)=-(g_L_R(t_elem));
% 500, 451
Y(t_elem,t_elem-capillary_segments+1)= - (g_d_u(t_elem));

% 452 - 499
% no corner last row
for i = (t_elem- capillary_segments + 2) : 1 :  t_elem  -1 
     Y(i,i) = (g_d_u(i)+g_L_R(i-1)+g_L_R(i));
     Y(i,i-1) = -(g_L_R(i-1));
     Y(i,i+1) = -(g_L_R(i));
     Y(i,i-capillary_segments) = -(g_d_u(i));
end

% no corner first column
%-----------------------------------------------------------------
%----------------------------------------------------------------
% i = 51, 101, 151....
for i = capillary_segments + 1 :  capillary_segments : t_elem - 2 * capillary_segments+1  
     Y(i,i) = g_d_u(i)+ g_d_u(capillary_segments+i)+g_L_R(i)+g_L_R(i+capillary_segments-1);
     % Y(i,i) = g_d_u(i)+g_L_R(i)+g_L_R(i+capillary_segments-1);
     Y(i,i+1) = -(g_L_R(i));
     Y(i,i+capillary_segments) = -(g_d_u(capillary_segments+i));
     Y(i,i-capillary_segments) = -(g_d_u(i));
     Y(i,i+capillary_segments-1) = -(g_L_R(i+capillary_segments-1));
end

% i = 100, 150, 200 ....
for i = 2*capillary_segments :  capillary_segments : t_elem - capillary_segments 
     Y(i,i) = g_L_R(i) + g_d_u(capillary_segments+i)+g_L_R(i-1)+g_L_R(i);
     % Y(i,i) = g_L_R(i) +g_L_R(i-1)+g_L_R(i);
     Y(i,i-1) = -(g_L_R(i-1));
     Y(i,i+capillary_segments) = -(g_d_u(capillary_segments+i));
     Y(i,i-capillary_segments+1) = -(g_L_R(i));
     Y(i,i-capillary_segments)=-(g_L_R(i));
end


for j = 1:1:tissue_layers-2 
    for i = 1+(1+j*capillary_segments):1: (j+1) * capillary_segments -1
      Y(i,i) =  g_d_u(i) + g_d_u(capillary_segments+i)+g_L_R(i-1)+ g_L_R(i);
      % Y(i,i) =  g_d_u(i)+g_L_R(i-1)+ g_L_R(i);
        Y(i,i-1) = -(g_L_R(i-1));
        Y(i,i+1) = -(g_L_R(i));
        Y(i,i-capillary_segments)= -(g_d_u(i));
        Y(i,i+capillary_segments)= -(g_d_u(capillary_segments+i));
    end 
end

% for j = 1:t_elem
%     for i = 1:t_elem
%         % Y_Cdt(i,j) = ((1/t_cap(i))*SecPerBeatPerCycle(cycle)) .* Y(i,j);
%         % Y_Cdt(i,j) = ((1/Cijt_tissue_capacitance(i))*secperbeat*(1/1000)) .* Y(i,j);
%         Y_Cdt(i,j) = ((1/Cijt_tissue_capacitance(i))*dt_02) .* Y(i,j);
%         % Y_Cdt(i,j) = ((1/t_cap(i))*dt) .* Y(i,j);
%     end   
% end

% Vectorized loop of jamal's original code^^
Y_Cdt = (dt_02 ./ Cijt_tissue_capacitance(:)) .* Y;

% AdmittanceModule = Y_Cdt;

end % END OF FUNCTION
