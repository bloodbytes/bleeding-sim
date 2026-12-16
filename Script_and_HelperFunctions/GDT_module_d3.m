function prod = GDT_module_d3( ...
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
    )

   % Minute(1:duration)=0 ; 
   % if cycle == tensec(cycle==tensec) % run oxygenation module every 10 sec
   % if cycle == mintimer(cycle==mintimer)
   % if mod(cycle,sectomin) == 0    
   if mod(cycle,sectomin) == 0    
       Minute = cycle/sectomin ;
    
%in R script, if i > 45 
    if (Minute > (phaseFour/sectomin - equilibrationC) - t_labs) %phaseFour = (70 - 10)=60min, 60-15min = 45 
      n = cycle - 10*sectomin ; 
      m = cycle - 10*sectomin ;
    end

    if (Minute>=(phaseThree/sectomin - equilibrationC)) %phaseFour = (40 - 10)=30min 
      o = cycle - 9*sectomin ;
    end

% in GDT module:
% GDT_WB_CCT_postED = 0; % if 1 = give CCT as GDT
% GDT_WB_CCT_postED = 1; % if 2 = give WB as GDT therapy

PostLabs_PreRecov = (cycle >= phaseFourB && cycle <= phaseFive);

% ---------------------------------
% Start of give_RBC -------------------------------
% ---------------------------------

if (cycle >= phaseFourB && isnan(give_rbc(cycle)) && GDT_WB_CCT_postED == 0) 
    rbcposend = [ones(1,OR_flowspeed*sectomin), zeros(1,OR_TimeToChangeBag*sectomin)] ;
    rbc_d = [ones(1,Recovery_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin) ] ;

    % Labs come back at PhaseFourB (min = 91), then at 8=mod(Minute,15) (Minute = 98) 
    % check if SBP < 90 or Hb between 8-10:
    % If yes give blood product -> Could think about making the "15" a variable so that it can be easily changed...

    RBC_SBP_eval = min(SBP(o:cycle)) < SBP_minGDT;
    RBC_Hgb_eval1 = (Hb_level_avg(n) >= Hb_min_GDT && Hb_level_avg(n) < Hb_moderate_GDT) ;
    RBC_Hgb_eval2 = (Hb_level_avg(n) < Hb_min_GDT) ;

    % if (cycle >= phaseFourB && cycle <= phaseFive &&  8 == mod(Minute,t_labs) && (min(SBP(o:cycle-1))<SBP_minGDT || (Hb_level_avg(n)>=Hb_min_GDT && Hb_level_avg(n)<Hb_moderate_GDT) ))
    % if (cycle >= phaseFourB && cycle <= phaseFive &&  8 == mod(Minute,t_labs) && (min(SBP(o:cycle))<SBP_minGDT || (Hb_level_avg(n)>=Hb_min_GDT && Hb_level_avg(n)<Hb_moderate_GDT) ))
    if PostLabs_PreRecov &&  8 == mod(Minute,t_labs) && (RBC_SBP_eval || RBC_Hgb_eval1)
        % increase counter for blood product number -------
        % tmp_rbc = tmp_rbc + 1 ;
        % -------------------------------------------------
        if (length(give_rbc(1:cycle)) + 7*sectomin <= phaseFive) 
            give_rbc(cycle:cycle+7*sectomin-1) = [repmat(rbcposend, [1,1])]'; % add [ 1 1 1 1 1 1 0 ] to the end of the give_rbc talbe
        elseif (length(give_rbc(1:cycle)) + 7*sectomin > phaseFive) % if give_rbc table > phaseFive
            a = phaseFive - length(give_rbc(1:cycle)) ; % a = difference that "a" is "over" phaseFive
            b = 7*sectomin - a ; % b is the difference between amnt you are over and "a"           
            c = round((b-(1*sectomin))/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ; % c is 
            % rbc_a = ones(1,a);
            % rbc_c = [ones(1,c*sectomin), zeros(1,OR_TimeToChangeBag*sectomin)] ;

            % vol_infused = length(a) * OR_flowspeed
            % vol_remaining = mlper_rbc - vol_infused
            % Recov_Transfuse = ceil(vol_remaining/Recovery_flowspeed)
            % pulse_c = [ones(1, Recov_Transfuse), zeros(1,TimeToChangeBag*sectomin)]

            % OR pulse
            pulse_a_min = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];
            a_min       = a / sectomin;
            pattern_a   = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            rbc_a       = repelem(pattern_a, sectomin);

            % Recovery pulse
            pulse_c_min = [ones(1,c), zeros(1,TimeToChangeBag)];
            pattern_c   = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            rbc_c       = repelem(pattern_c, sectomin);

            if (b <= 1*sectomin)
                % give_rbc(cycle:phaseFive) = [repmat(rbc_a,[1,1]), zeros(1,b)]'; %
                give_rbc(cycle:(cycle+length(rbc_a)+b-1)) = [repmat(rbc_a,[1,1]), zeros(1,b)]';
            elseif (b > 1*sectomin)
    %           give_rbc = [give_rbc, repmat(rbc_a,[1,1]), repmat(rbc_c, [1,c+2]) ]
                give_rbc(cycle:(phaseFive+(c+TimeToChangeBag)*sectomin)-1) = [repmat(rbc_a(1:a),1), repmat(rbc_c(1:(c+TimeToChangeBag)*sectomin),1) ]' ;
            end
        end
    % elseif (cycle >= phaseFourB && cycle <= phaseFive && 8 == mod(Minute,t_labs) && (min(SBP(o:cycle))<SBP_minGDT || Hb_level_avg(n)<Hb_min_GDT))
    elseif PostLabs_PreRecov && 8 == mod(Minute,t_labs) && (RBC_SBP_eval || RBC_Hgb_eval2)
        % increase counter for blood product number -------
        % tmp_rbc = tmp_rbc + 1 ;
        % -------------------------------------------------

        if (length(give_rbc(1:cycle))+14*sectomin <= phaseFive)
          % give_rbc = [give_rbc, repmat(rbcposend,[1,2])];
          give_rbc(cycle:cycle+14*sectomin-1) = [repmat(rbcposend,[1,2])]';
        elseif (length(give_rbc(1:cycle))+ 7*sectomin <= phaseFive)
          a = phaseFive - length(give_rbc(1:cycle)) ;
          b = 14*sectomin - a ;
          c = round((b-1*sectomin)/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ;
          % rbc_a = ones(1,a);
          % rbc_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;

          % OR pulse
          pulse_a_min = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];
          a_min       = a / sectomin;
          pattern_a   = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
          rbc_a       = repelem(pattern_a, sectomin);

          % Recovery pulse
          pulse_c_min = [ones(1,c), zeros(1,TimeToChangeBag)];
          pattern_c   = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
          rbc_c       = repelem(pattern_c, sectomin);

          if (b <= (1*sectomin))
            % give_rbc = [ give_rbc, repmat(rbc_a,[1,1]), zeros(1,b) ] ;
            give_rbc(cycle:(cycle+a+b-1)) = [repmat(rbc_a,[1,1]), zeros(1,b) ]' ;
          elseif (b > (1*sectomin))
            % give_rbc = [ give_rbc, repmat(rbc_a,[1,1]), repmat(rbc_c, [1,c+TimeToChangeBag]) ] ;
            give_rbc(cycle:(cycle+a+length(rbc_c)-1)) = [repmat(rbc_a,[1,1]), repmat(rbc_c, [1,1]) ]' ;
          end

       elseif (length(give_rbc(1:cycle))+7*sectomin > phaseFive)
            % increase counter for blood product number -------
            % tmp_rbc = tmp_rbc + 1 ;
            % -------------------------------------------------
            
            a = phaseFive - length(give_rbc(1:cycle)) ;
            b = 7*sectomin - a ;
            c = round((b-1*sectomin)/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ;
            % rbc_a = ones(1,a);
            % rbc_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;
            % OR pulse
            pulse_a_min = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];
            a_min       = a / sectomin;
            pattern_a   = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            rbc_a       = repelem(pattern_a, sectomin);

            % Recovery pulse
            pulse_c_min = [ones(1,c), zeros(1,TimeToChangeBag)];
            pattern_c   = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            rbc_c       = repelem(pattern_c, sectomin);

            if (b<= 1*sectomin)
                give_rbc(cycle:(cycle+a+b+length(rbc_d)-1)) = [ repmat(rbc_a,[1,1]), zeros(1,b), repmat(rbc_d,[1,1]) ] ;
                % give_rbc(cycle:phaseFive) = [ repmat(rbc_a,[1,1]), zeros(1,b) ] ;
            elseif (b > 1*sectomin)
                % give_rbc = [ give_rbc, repmat(rbc_a,[1,1]), repmat(rbc_c, [1,c+2]), repmat(rbc_d,[1,1]) ] ;
                give_rbc(cycle:(cycle+a+length(rbc_c)+length(rbc_d)-1)) = [ repmat(rbc_a,[1,1]), repmat(rbc_c, [1,1]), repmat(rbc_d,[1,1]) ] ;
            end
        end
    elseif (cycle > phaseFive && cycle <= duration && 22 == mod(Minute,2*t_labs) && Hb_level_avg(n) >= Hb_min_GDT && Hb_level_avg(n) < Hb_moderate_GDT)
        % increase counter for blood product number -------
        % tmp_rbc = tmp_rbc + 1 ;
        % -------------------------------------------------
        
        % give_rbc = [ give_rbc, repmat(rbc_d,[1,1]) ] ;
        give_rbc(cycle:cycle+length(rbc_d)-1) = repmat(rbc_d,[1,1]) ;

    elseif (cycle > phaseFive && cycle <= duration && 22 == mod(Minute,2*t_labs) && Hb_level_avg(n) < Hb_min_GDT)
        % increase counter for blood product number -------
        % tmp_rbc = tmp_rbc + 1 ;
        % -------------------------------------------------
        
        % give_rbc = [ give_rbc, repmat(rbc_d,[1,2]) ] ;
        give_rbc(cycle:cycle+2*length(rbc_d)-1) = repmat(rbc_d,[1,2]) ;
        
    end

end % end of if (cycle >= phaseFourB && isnan(give_rbc(cycle+1)) && GDT_WB_CCT_postED == 0) 

% if INR_avg(cycle)>=INR_low_GDT
%     "pause"
% end

% ------------------------------------
% ------ Give Plasma -----------------
% ------------------------------------
  if (cycle>=phaseFourB && isnan(give_plasma(cycle)) && GDT_WB_CCT_postED == 0 )

    plasma_ORunit_pulse = [ones([1,OR_flowspeed*sectomin]), zeros([1,OR_TimeToChangeBag*sectomin])];
    plas_d = [ones(1,Recovery_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin) ] ;

    PlasCheckTime = (9 == mod(Minute,t_labs));
    PlasCheckTime_Recovery = (24 == mod(Minute,2*t_labs));
    Plas_INR_eval1 = (INR_avg(n)>=INR_low_GDT && INR_avg(n)<INR_high_GDT);
    Plas_INR_eval2 = (INR_avg(n)>=INR_high_GDT);

% n here used to represent time value of ~10min ago when labs would be
% collected: n = cycle - 10*sectomin ; 
      if PostLabs_PreRecov && PlasCheckTime && Plas_INR_eval1
        if (length(give_plasma(1:cycle)) + 7*sectomin <= phaseFive)
          give_plasma((Minute*sectomin):(Minute+7)*sectomin-1) = [repmat(plasma_ORunit_pulse,[1,1])] ; 
          % increase counter for blood product number -------
          % tmp_plasma = tmp_plasma + 1 ;
          % -------------------------------------------------
        elseif (length(give_plasma(1:cycle)) + 7*sectomin > phaseFive)
          % increase counter for blood product number -------
          % tmp_plasma = tmp_plasma + 1 ;
          % -------------------------------------------------         
          a = phaseFive - length(give_plasma(1:cycle)) ; 
          b = 7*sectomin - a ;
          c = round((b-1*sectomin)/(OR_flowspeed*sectomin) * Recovery_flowspeed,0) ;
          % plas_a = ones(1,a);
          % plas_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;

          % vol_infused = length(a) * OR_flowspeed
          % vol_remaining = mlper_plasma - vol_infused
          % Recov_Transfuse = ceil(vol_remaining/Recovery_flowspeed)
          % pulse_c = [ones(1, Recov_Transfuse), zeros(1,TimeToChangeBag*sectomin)]


          pulse_a_min  = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];          % 7-minute pattern
          a_min        = a / sectomin;                      % convert a (samples) -> minutes
          pattern_a    = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
          plas_a       = repelem(pattern_a, sectomin);       % expand each minute -> sectomin samples

          pulse_c_min  = [ones(1,c), zeros(1,TimeToChangeBag)];           % (c+2)-minute pattern
          pattern_c    = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
          plas_c       = repelem(pattern_c, sectomin);       % expand to samples


          if (b<= 1*sectomin)
            % give_plasma(cycle:phaseFive) = [repmat(plas_a,[1,1]), zeros(1,b) ]' ;
            % give_plasma(cycle:(phaseFive+length(b))) = [repmat(plas_a,[1,1]), zeros(1,b) ]' ;
            give_plasma(cycle:(cycle+length(plas_a)+b-1)) = [repmat(plas_a,[1,1]), zeros(1,b) ]' ;
          elseif (b > 1*sectomin)
            % give_plasma(cycle:phaseFive) = [repmat(plas_a,[1,1]), repmat(plas_c, [1,c+2]) ]' ;
            give_plasma(cycle:(phaseFive+(c+TimeToChangeBag)*sectomin)-1) = [repmat(plas_a,1), repmat(plas_c(1:((c+TimeToChangeBag)*sectomin)),1) ]' ;
          end
        end
      elseif (PostLabs_PreRecov && PlasCheckTime && Plas_INR_eval2)
        if (length(give_plasma(1:cycle))+14*sectomin <= phaseFive)
            % increase counter for blood product number -------
            % tmp_plasma = tmp_plasma + 1 ;
            % -------------------------------------------------            
            % give_plasma = [ give_plasma, repmat[plas_posend, (1,2)] ] ;          
            give_plasma((Minute*sectomin):(Minute+14)*sectomin-1) = [repmat(plasma_ORunit_pulse,[1,2])]' ; 

        elseif (length(give_plasma(1:cycle))+ 7*sectomin <= phaseFive ...
             && length(give_plasma(1:cycle))+ 14*sectomin > phaseFive)
            % increase counter for blood product number -------
            % tmp_plasma = tmp_plasma + 1 ;
            % -------------------------------------------------
            a = phaseFive - length(give_plasma(1:cycle)) ;
            b = 14*sectomin - a ;
            c = round((b-1*sectomin)/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ;
            
            % plas_a = ones(1,a);
            % plas_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;

            % pulse_a_min  = [ones(1,6), zeros(1,1)];          % 7-minute pattern
            % pulse_a_min  = [ones(1,6), zeros(1,1)];          % 7-minute pattern
            pulse_a_min  = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];          % 7-minute pattern
            a_min        = a / sectomin;                      % convert a (samples) -> minutes
            pattern_a    = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            plas_a       = repelem(pattern_a, sectomin);       % expand each minute -> sectomin samples
            
            pulse_c_min  = [ones(1,c), zeros(1,TimeToChangeBag)];           % (c+2)-minute pattern
            pattern_c    = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            plas_c       = repelem(pattern_c, sectomin);       % expand to samples

            
            if (b<=1*sectomin)
                % give_plasma(cycle:phaseFive) = [repmat(plas_a, [1,1]), zeros(1, b) ]' ;
                give_plasma(cycle:(cycle+length(plas_a)+b-1)) = [repmat(plas_a, [1,1]), zeros(1, b) ]' ;
            elseif (b > 1*sectomin)
                % give_plasma(cycle:phaseFive) = [repmat(plas_a, [1,1]), repmat(plas_c, [1,c+2]) ]' ;
                % give_plasma(cycle:phaseFive) = [plas_a, plas_c]';
                give_plasma(cycle : (phaseFive + (c+TimeToChangeBag)*sectomin - 1)) = [plas_a, plas_c]';
            end          
        elseif (length(give_plasma(1:cycle))+7*sectomin > phaseFive)
             % increase counter for blood product number -------
            % tmp_plasma = tmp_plasma + 1 ;
            % -------------------------------------------------
            a = phaseFive - length(give_plasma(1:cycle)) ;
            b = 7*sectomin - a ;
            c = round((b-1*sectomin)/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ;
            % plas_a = ones(1,a);
            % plas_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;   
            pulse_a_min  = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];          % 7-minute pattern
            a_min        = a / sectomin;                      % convert a (samples) -> minutes
            pattern_a    = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            plas_a       = repelem(pattern_a, sectomin);       % expand each minute -> sectomin samples

            pulse_c_min  = [ones(1,c), zeros(1,TimeToChangeBag)];           % (c+2)-minute pattern
            pattern_c    = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            plas_c       = repelem(pattern_c, sectomin);       % expand to samples

            if (b<=1*sectomin)
                give_plasma( cycle :(cycle+a+b+length(plas_d)-1) ) = [ repmat(plas_a, [1,1]), zeros(1,b), repmat(plas_d, [1,1]) ] ;
            elseif (b > 1*sectomin)
                give_plasma(cycle:(cycle+a+length(plas_c)+length(plas_d)-1)) = [ repmat(plas_a,[1,1]), repmat(plas_c, [1,1]), repmat(plas_d,[1,1]) ] ; 
            end
        end
      elseif ( cycle>phaseFive && cycle<=duration && PlasCheckTime_Recovery && Plas_INR_eval1)        
        % increase counter for blood product number -------
        % tmp_plasma = tmp_plasma + 1 ;
        % -------------------------------------------------
        give_plasma(cycle:cycle+length(plas_d)-1) = repmat(plas_d, [1,1]) ;

      elseif ( cycle>phaseFive && cycle<=duration && PlasCheckTime_Recovery && Plas_INR_eval2)        
        % increase counter for blood product number -------
        % tmp_plasma = tmp_plasma + 1 ;
        % -------------------------------------------------
        give_plasma(cycle:cycle+2*length(plas_d)-1) = repmat(plas_d, [1,2]) ;

      end % end of: (cycle >= phaseFourB && cycle <= phaseFive && 9 == mod(Minute,15) && INR_avg(n)>=INR_low_GDT && INR_avg(n)<INR_high_GDT)
  end % end of: if (cycle>phaseFourB && isnan(give_plasma(cycle)))

% ------------------------------------
% ------ End of Give Plasma ----------
% ------------------------------------

% ------------------------------------
% ------ Start of Give Platelet ----------
% ------------------------------------

if (cycle>=phaseFourB && isnan(give_platelet(cycle))  && GDT_WB_CCT_postED == 0)
    plt_ORpulse = [ones([1,OR_flowspeed*sectomin]), zeros([1,OR_TimeToChangeBag*sectomin])];
    plt_d = [ones(1,Recovery_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin) ] ;

    if (cycle>=phaseFourB && cycle<=phaseFive && 9 == mod(Minute,t_labs) && Adjusted_platelet_count_avg(n)<Adjusted_platelet_low_GDT)
        if (length(give_platelet(1:cycle))+7*sectomin <= phaseFive)
            % increase counter for blood product number -------
            % tmp_plt = tmp_plt + 1 ;
            % -------------------------------------------------
       
            % give_platelet(cycle-6*sectomin:cycle) = [repmat(plt_ORpulse,[1,1])];
            give_platelet((Minute)*sectomin:(Minute+7)*sectomin-1) = [repmat(plt_ORpulse,[1,1])];
        elseif (length(give_platelet(1:cycle))+7*sectomin > phaseFive)
            % increase counter for blood product number -------
            % tmp_plt = tmp_plt + 1 ;
            % -------------------------------------------------
            a = phaseFive - length(give_platelet(1:cycle)) ;
            b = 7*sectomin - a ;
            c = round((b-1*sectomin)/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ;
            % plt_a = ones(1,a);
            % plt_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;  

            pulse_a_min  = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];          % 7-minute pattern
            a_min        = a / sectomin;                      % convert a (samples) -> minutes
            pattern_a    = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            plt_a       = repelem(pattern_a, sectomin);       % expand each minute -> sectomin samples

            pulse_c_min  = [ones(1,c), zeros(1,TimeToChangeBag)];           % (c+2)-minute pattern
            pattern_c    = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            plt_c       = repelem(pattern_c, sectomin);       % expand to samples

            if (b<=1*sectomin)
                % give_platelet(cycle:phaseFive) = [repmat(plt_a, [1,1]), zeros(1,b)]' ;
                % give_platelet(cycle:phaseFive) = [repmat(plt_a, [1,1]), zeros(1,b)]' ;
                give_platelet(cycle:(cycle+length(plt_a)+b-1)) = [repmat(plt_a,[1,1]), zeros(1,b)]';
            elseif (b > 1*sectomin)
                % give_platelet(cycle:phaseFive) = [repmat(plt_a, [1,1]), repmat(plas_c, [1,c+2]) ]' ;
                give_platelet(cycle:(cycle+a+length(plt_c)-1)) = [repmat(plt_a,[1,1]), repmat(plt_c, [1,1]) ]' ;
            end
        end
    elseif ( cycle > phaseFive && cycle <= duration && 24 == mod(Minute,2*t_labs) && Adjusted_platelet_count_avg(n)<Adjusted_platelet_low_GDT)
        % increase counter for blood product number -------
        % tmp_plt = tmp_plt + 1 ;
        % -------------------------------------------------
        give_platelet(cycle:cycle+length(plt_d)-1) = repmat(plt_d,[1,1]);               
    end % end of if (cycle>=phaseFourB && cycle<=phaseFive && GDT_WB_CCT_postED == 0 && 9 == mod(Minute,15) && Adjusted_platelet_count_avg(n)<Adjusted_platelet_low_GDT)
end % end of if (cycle>=phaseFourB && isnan(give_platelet(cycle)))

% ------------------------------------
% ------ End of Give Platelet ----------
% ------------------------------------
   

% ---------------------------------
% Start of give_WB (if WB GDT module) -------------------------------
% ---------------------------------

wb_posend = [ones(1,OR_flowspeed*sectomin), zeros(1,OR_TimeToChangeBag*sectomin)] ;
wb_d = [ones(1,Recovery_flowspeed*sectomin), zeros(1,TimeToChangeBag*sectomin) ] ;

PostLabs_PreRecov = (cycle >= phaseFourB && cycle <= phaseFive);
WB_SBP_eval = min(SBP(o:cycle))<= SBP_minGDT;
WB_Hgb_eval = Hb_level_avg(n)<=Hb_moderate_GDT;
WB_Hgb_eval_2 = Hb_level_avg(n)>Hb_moderate_GDT;
WB_INR_eval = INR_avg(n)>=INR_low_GDT;
WB_INR_eval_2 = INR_avg(n)<INR_low_GDT;
WB_plt_eval = Adjusted_platelet_count_avg(n)<Adjusted_platelet_low_GDT;
WB_plt_eval_2 = Adjusted_platelet_count_avg(n) > Adjusted_platelet_low_GDT;

if (cycle >= phaseFourB && isnan(give_wb(cycle)) && GDT_WB_CCT_postED == 1) 
    if (PostLabs_PreRecov &&  8 == mod(Minute,t_labs) && ...
            (WB_SBP_eval || (WB_Hgb_eval && WB_INR_eval && WB_plt_eval) ))
        % increase counter for blood product number -------
        % tmp_wb = tmp_wb + 1 ;
        % -------------------------------------------------
        
        if (length(give_wb(1:cycle)) + 7*sectomin <= phaseFive) 
            give_wb(cycle:cycle+7*sectomin-1) = [repmat(wb_posend, [1,1])]'; % add [ 1 1 1 1 1 1 0 ] to the end of the give_wb talbe
        elseif (length(give_wb(1:cycle)) + 7*sectomin > phaseFive) % if give_wb table > phaseFive
            a = phaseFive - length(give_wb(1:cycle)) ; % a = difference that "a" is "over" phaseFive
            b = 7*sectomin - a ; % b is the difference between amnt you are over and "a"
            c = round((b-(1*sectomin))/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ; % c is 
            % wb_a = ones(1,a);
            % wb_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;

            pulse_a_min  = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];          % 7-minute pattern
            a_min        = a / sectomin;                      % convert a (samples) -> minutes
            pattern_a    = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            wb_a       = repelem(pattern_a, sectomin);       % expand each minute -> sectomin samples

            pulse_c_min  = [ones(1,c), zeros(1,TimeToChangeBag)];           % (c+2)-minute pattern
            pattern_c    = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            wb_c       = repelem(pattern_c, sectomin);       % expand to samples

            if (b <= 1*sectomin)
                % give_wb(cycle:phaseFive) = [repmat(wb_a,[1,1]), zeros(1,b)]'; %
                give_wb(cycle:(cycle+length(wb_a)+b-1)) = [repmat(wb_a,[1,1]), zeros(1,b)]';
            elseif (b > 1*sectomin)
                % give_wb = [give_wb, repmat(wb_a,[1,1]), repmat(wb_c, [1,c+2]) ]
                % give_wb(cycle:(phaseFive+(c+TimeToChangeBag)*sectomin)-1) = [repmat(wb_posend(1:a),1), repmat(wb_c(1:(c+TimeToChangeBag)*sectomin),1) ]' ;
                give_wb(cycle : (phaseFive + (c+TimeToChangeBag)*sectomin - 1)) = [wb_a, wb_c]';

            end
        end
    elseif (...
            WB_SBP_eval && 8 == mod(Minute,t_labs) && ...
            min(SBP(o:cycle))>SBP_minGDT && ...
            (WB_Hgb_eval_2 || WB_INR_eval_2 || WB_plt_eval_2) ...
            )
        % increase counter for blood product number -------
        % tmp_wb = tmp_wb + 1 ;
        % -------------------------------------------------

        if Hb_level_avg(n)<=Hb_moderate_GDT
            rbcposend = [ones(1,OR_flowspeed*sectomin), zeros(1,OR_TimeToChangeBag*sectomin)] ;
            give_rbc(cycle:cycle+14*sectomin-1) = [repmat(rbcposend,[1,2])]';        
        end

        % --- RBC ---
        % if Hb_level_avg(n)<=Hb_moderate_GDT
        %     % FIX: original wrote unconditionally to cycle+14*sectomin-1, which can
        %     % run past duration near the end of the simulation. Now bounded the same
        %     % way every other give_* block in this file is bounded.
        %     if (length(give_rbc(1:cycle))+14*sectomin <= phaseFive)
        %         give_rbc(cycle:cycle+14*sectomin-1) = [repmat(rbcposend,[1,2])]';
        %     elseif (length(give_rbc(1:cycle))+7*sectomin <= phaseFive)
        %         a = phaseFive - length(give_rbc(1:cycle));
        %         b = 14*sectomin - a;
        %         c = round((b-1*sectomin)/(6*sectomin)*12,0);
        %         rbc_a = ones(1,a);
        %         rbc_c = [ones(1,c*sectomin), zeros(1,2*sectomin)];
        %         if (b <= (1*sectomin))
        %             give_rbc(cycle:(cycle+a+b-1)) = [repmat(rbc_a,[1,1]), zeros(1,b)]';
        %         elseif (b > (1*sectomin))
        %             give_rbc(cycle:(cycle+a+length(rbc_c)-1)) = [repmat(rbc_a,[1,1]), repmat(rbc_c,[1,1])]';
        %         end
        %     elseif (length(give_rbc(1:cycle))+7*sectomin > phaseFive)
        %         a = phaseFive - length(give_rbc(1:cycle));
        %         b = 7*sectomin - a;
        %         c = round((b-1*sectomin)/(6*sectomin)*12,0);
        %         rbc_a = ones(1,a);
        %         rbc_c = [ones(1,c*sectomin), zeros(1,2*sectomin)];
        %         if (b <= 1*sectomin)
        %             give_rbc(cycle:(cycle+a+b+length(rbc_d)-1)) = [repmat(rbc_a,[1,1]), zeros(1,b), repmat(rbc_d,[1,1])];
        %         elseif (b > 1*sectomin)
        %             give_rbc(cycle:(cycle+a+length(rbc_c)+length(rbc_d)-1)) = [repmat(rbc_a,[1,1]), repmat(rbc_c,[1,1]), repmat(rbc_d,[1,1])];
        %         end
        %     end
        % end



        if INR_avg(n)>=INR_low_GDT
            plasma_ORunit_pulse = [ones([1,OR_flowspeed*sectomin]), zeros([1,OR_TimeToChangeBag*sectomin])];
            give_plasma(cycle:cycle+14*sectomin-1) = [repmat(plasma_ORunit_pulse,[1,2])]';
        end

        % % --- Plasma ---
        % if INR_avg(n)>=INR_low_GDT
        %     if (length(give_plasma(1:cycle))+14*sectomin <= phaseFive)
        %         give_plasma(cycle:cycle+14*sectomin-1) = [repmat(plasma_ORunit_pulse,[1,2])]';
        %     elseif (length(give_plasma(1:cycle))+7*sectomin <= phaseFive)
        %         a = phaseFive - length(give_plasma(1:cycle));
        %         b = 14*sectomin - a;
        %         c = round((b-1*sectomin)/(6*sectomin)*12,0);
        %         plas_a = ones(1,a);
        %         plas_c = [ones(1,c*sectomin), zeros(1,2*sectomin)];
        %         if (b <= (1*sectomin))
        %             give_plasma(cycle:(cycle+a+b-1)) = [repmat(plas_a,[1,1]), zeros(1,b)]';
        %         elseif (b > (1*sectomin))
        %             give_plasma(cycle:(cycle+a+length(plas_c)-1)) = [repmat(plas_a,[1,1]), repmat(plas_c,[1,1])]';
        %         end
        %     elseif (length(give_plasma(1:cycle))+7*sectomin > phaseFive)
        %         a = phaseFive - length(give_plasma(1:cycle));
        %         b = 7*sectomin - a;
        %         c = round((b-1*sectomin)/(6*sectomin)*12,0);
        %         plas_a = ones(1,a);
        %         plas_c = [ones(1,c*sectomin), zeros(1,2*sectomin)];
        %         if (b <= 1*sectomin)
        %             give_plasma(cycle:(cycle+a+b+length(plas_d)-1)) = [repmat(plas_a,[1,1]), zeros(1,b), repmat(plas_d,[1,1])];
        %         elseif (b > 1*sectomin)
        %             give_plasma(cycle:(cycle+a+length(plas_c)+length(plas_d)-1)) = [repmat(plas_a,[1,1]), repmat(plas_c,[1,1]), repmat(plas_d,[1,1])];
        %         end
        %     end
        % end

        if Adjusted_platelet_count_avg(n)<=Adjusted_platelet_low_GDT
            plt_ORpulse = [ones([1,OR_flowspeed*sectomin]), zeros([1,OR_TimeToChangeBag*sectomin])];
            give_platelet(cycle:cycle+14*sectomin-1) = [repmat(plt_ORpulse,[1,2])]';
        end
        % --- Platelets ---
        % if Adjusted_platelet_count_avg(n)<=Adjusted_platelet_low_GDT
        %     if (length(give_platelet(1:cycle))+14*sectomin <= phaseFive)
        %         give_platelet(cycle:cycle+14*sectomin-1) = [repmat(plt_ORpulse,[1,2])]';
        %     elseif (length(give_platelet(1:cycle))+7*sectomin <= phaseFive)
        %         a = phaseFive - length(give_platelet(1:cycle));
        %         b = 14*sectomin - a;
        %         c = round((b-1*sectomin)/(6*sectomin)*12,0);
        %         plt_a = ones(1,a);
        %         plt_c = [ones(1,c*sectomin), zeros(1,2*sectomin)];
        %         if (b <= (1*sectomin))
        %             give_platelet(cycle:(cycle+a+b-1)) = [repmat(plt_a,[1,1]), zeros(1,b)]';
        %         elseif (b > (1*sectomin))
        %             give_platelet(cycle:(cycle+a+length(plt_c)-1)) = [repmat(plt_a,[1,1]), repmat(plt_c,[1,1])]';
        %         end
        %     elseif (length(give_platelet(1:cycle))+7*sectomin > phaseFive)
        %         a = phaseFive - length(give_platelet(1:cycle));
        %         b = 7*sectomin - a;
        %         c = round((b-1*sectomin)/(6*sectomin)*12,0);
        %         plt_a = ones(1,a);
        %         plt_c = [ones(1,c*sectomin), zeros(1,2*sectomin)];
        %         if (b <= 1*sectomin)
        %             give_platelet(cycle:(cycle+a+b+length(plt_d)-1)) = [repmat(plt_a,[1,1]), zeros(1,b), repmat(plt_d,[1,1])];
        %         elseif (b > 1*sectomin)
        %             give_platelet(cycle:(cycle+a+length(plt_c)+length(plt_d)-1)) = [repmat(plt_a,[1,1]), repmat(plt_c,[1,1]), repmat(plt_d,[1,1])];
        %         end
        %     end
        % end



        if (length(give_wb(1:cycle))+14*sectomin <= phaseFive)
            % give_wb = [give_wb, repmat(wb_posend,[1,2])];
            give_wb(cycle:cycle+14*sectomin-1) = [repmat(wb_posend,[1,2])]';
        elseif (length(give_wb(1:cycle))+7*sectomin <= phaseFive)
            a = phaseFive - length(give_wb(1:cycle)) ;
            b = 14*sectomin - a ;
            c = round((b-1*sectomin)/(OR_flowspeed*sectomin)*12,0) ;
            % wb_a = ones(1,a);
            % wb_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;
            pulse_a_min  = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];          % 7-minute pattern
            a_min        = a / sectomin;                      % convert a (samples) -> minutes
            pattern_a    = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            wb_a       = repelem(pattern_a, sectomin);       % expand each minute -> sectomin samples

            pulse_c_min  = [ones(1,c), zeros(1,TimeToChangeBag)];           % (c+2)-minute pattern
            pattern_c    = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            wb_c       = repelem(pattern_c, sectomin);       % expand to samples


            if (b <= (1*sectomin))
                % give_wb = [ give_wb, repmat(wb_a,[1,1]), zeros(1,b) ] ;
                give_wb(cycle:(cycle+a+b-1)) = [repmat(wb_a,[1,1]), zeros(1,b) ]' ;
            elseif (b > (1*sectomin))
                % give_wb = [ give_wb, repmat(wb_a,[1,1]), repmat(wb_c, [1,c+2]) ] ;
                give_wb(cycle:(cycle+a+length(wb_c)-1)) = [repmat(wb_a,[1,1]), repmat(wb_c, [1,1]) ]' ;
            end
        elseif (length(give_wb(1:cycle))+7*sectomin > phaseFive)
            % increase counter for blood product number -------
            % tmp_wb = tmp_wb + 1 ;
            % -------------------------------------------------
            a = phaseFive - length(give_wb(1:cycle)) ;
            b = 7*sectomin - a ;
            c = round((b-1*sectomin)/(OR_flowspeed*sectomin)*Recovery_flowspeed,0) ;
            % wb_a = ones(1,a);
            % wb_c = [ones(1,c*sectomin), zeros(1,2*sectomin)] ;
            pulse_a_min  = [ones(1,OR_flowspeed), zeros(1,OR_TimeToChangeBag)];          % 7-minute pattern
            a_min        = a / sectomin;                      % convert a (samples) -> minutes
            pattern_a    = pulse_a_min(mod(0:a_min-1, length(pulse_a_min)) + 1);
            wb_a       = repelem(pattern_a, sectomin);       % expand each minute -> sectomin samples

            pulse_c_min  = [ones(1,c), zeros(1,TimeToChangeBag)];           % (c+2)-minute pattern
            pattern_c    = pulse_c_min(mod(0:(c+TimeToChangeBag)-1, length(pulse_c_min)) + 1);
            wb_c       = repelem(pattern_c, sectomin);       % expand to samples


            if (b<= 1*sectomin )
                give_wb(cycle:(cycle+a+b+length(wb_d)-1)) = [ repmat(wb_a,[1,1]), zeros(1,b), repmat(wb_d,[1,1]) ] ;
                % give_wb(cycle:phaseFive) = [ repmat(wb_a,[1,1]), zeros(1,b) ] ;
            elseif (b > 1*sectomin)
                % give_wb = [ give_wb, repmat(wb_a,[1,1]), repmat(wb_c, [1,c+2]), repmat(wb_d,[1,1]) ] ;
                give_wb(cycle:(cycle+a+length(wb_c)+length(wb_d)-1)) = [ repmat(wb_a,[1,1]), repmat(wb_c, [1,1]), repmat(wb_d,[1,1]) ] ;
            end
        end
    elseif (cycle > phaseFive && cycle <= duration && 22 == mod(Minute,2*t_labs) && Hb_level_avg(n) >= Hb_min_GDT && Hb_level_avg(n) < Hb_moderate_GDT)
        % increase counter for blood product number -------
        % tmp_wb = tmp_wb + 1 ;
        % -------------------------------------------------        
        give_wb(cycle:cycle+length(wb_d)-1) = repmat(wb_d,[1,1]) ;      
    elseif (cycle > phaseFive && cycle <= duration && 22 == mod(Minute,2*t_labs) && Hb_level_avg(n) < Hb_min_GDT)
        % increase counter for blood product number -------
        % tmp_wb = tmp_wb + 1 ;
        % -------------------------------------------------
        give_wb(cycle:cycle+2*length(wb_d)-1) = repmat(wb_d,[1,2]) ;        
    end %      if (cycle >= phaseFourB && cycle <= phaseFive &&  8 == mod(Minute,15) && (min(SBP(o:cycle-1))<SBP_minGDT || (Hb_level_avg(n)>=Hb_min_GDT && Hb_level_avg(n)<Hb_moderate_GDT) ))
end % if (cycle >= phaseFourB && isnan(give_wb(cycle+1)) && GDT_WB_CCT_postED == 1) 


   end % only re-assess pulse blood table every ~1 minute run this once every minute

% --------------------------------------------------------------------
% --------------------------------------------------------------------
% Remove any remaining "Na"s for this cycle and replace with a "0"
% --------------------------------------------------------------------
% --------------------------------------------------------------------

   if (cycle > phaseThree ) % If patient is in the ER
      if (isnan(give_rbc(cycle)))
        give_rbc(cycle)=0 ;
      end
   end

    if (cycle > phaseThree)
      if (isnan(give_plasma(cycle))) 
        give_plasma(cycle)=0 ;
      end
    end
    
    if (cycle > phaseThree)
      if (isnan(give_platelet(cycle)))
        give_platelet(cycle)=0 ;
      end
    end
    
    if (cycle > phaseThree)
      if (isnan(give_wb(cycle)))
        give_wb(cycle)=0 ;
      end
    end

    
% --------------------------------------------------------------------
% --------------------------------------------------------------------
% Truncate any additional values in pulse blood table and set to 0
% --------------------------------------------------------------------
% --------------------------------------------------------------------

    if (length(give_rbc) > duration)
      give_rbc = give_rbc(1:duration) ;
    end
    
    if (length(give_plasma) > duration)
      give_plasma = give_plasma(1:duration) ;
    end
    
    if (length(give_platelet) > duration)
      give_platelet = give_platelet(1:duration) ;
    end
    
    if (length(give_wb) > duration)
      give_wb = give_wb(1:duration) ;
    end

    pulse_blood_expanded(1:duration,1) = give_rbc ;
    pulse_blood_expanded(1:duration,2) = give_plasma ;
    pulse_blood_expanded(1:duration,3) = give_platelet ;
    pulse_blood_expanded(1:duration,4) = give_wb ;

    % Update the "prodnum" variable to give the next blood product for the
    % patient
        
    % First check to see if a new product was given -----------
    rb1 = pulse_blood_expanded(cycle-1,1) ;
    rb2 = pulse_blood_expanded(cycle,1) ;
    plas1 = pulse_blood_expanded(cycle-1,2) ;
    plas2 = pulse_blood_expanded(cycle,2) ;
    plt1 = pulse_blood_expanded(cycle-1,3) ;
    plt2 = pulse_blood_expanded(cycle,3) ;
    wb1 = pulse_blood_expanded(cycle-1,4) ;
    wb2 = pulse_blood_expanded(cycle,4) ; 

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


    % ------------------------------------------------------------------
    % ----------- Return key values of this function ----------------
    % ------------------------------------------------------------------

    % Return "pulseblood" table
    prod.pulse_blood_expanded = pulse_blood_expanded;

    % Return "prodnum" table w/ pulse_blood table with new blood product
    rbcprodnum(:,cycle) = pulse_blood_expanded(cycle,1) * RBCmatrix(:,tmp_rbc) ;
    plasprodnum(:,cycle) = pulse_blood_expanded(cycle,2) * Plasmamatrix(:,tmp_plasma) ;
    pltprodnum(:,cycle) = pulse_blood_expanded(cycle,3) * Plateletmatrix(:,tmp_plt) ;
    wbprodnum(:,cycle) = pulse_blood_expanded(cycle,4) * WBmatrix(:,tmp_wb) ;

    prod.rbc = rbcprodnum;
    prod.plas = plasprodnum;
    prod.plt = pltprodnum;
    prod.wb  = wbprodnum;

    % Return Unit Number
    prod.rbc_num = tmp_rbc;
    prod.plas_num = tmp_plasma;
    prod.plt_num = tmp_plt;
    prod.wb_num  = tmp_wb;

    prod.give_rbc = give_rbc;
    prod.give_plasma = give_plasma;
    prod.give_platelet = give_platelet;
    prod.give_wb = give_wb;

end
