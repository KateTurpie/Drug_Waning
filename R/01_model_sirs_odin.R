# ---------------------------------------------------------------------------- #

# ---- RSV Transmission Model ---- #

# Purpose : Defines the core age-structured RSV dynamic transmission model
# By : Kate Turpie
# Updated : 13-August-26


# ---------------------------------------------------------------------------- #

model_sirs <- odin2::odin(
  {
    # ---- ODE & Output ----
    
    # -- Population Level --
    update(S[]) <- S[i] - n_SI[i] - n_SP[i] + n_PS[i]
    update(S2[]) <- S2[i] - n_S2I[i] + n_RS[i]
    update(P[]) <- P[i] + n_SP[i] - n_PS[i] - n_PI[i]
    
    update(I[]) <- I[i] + n_SI[i] + n_S2I[i] + n_PI[i] - n_IR[i]

    update(R[]) <- R[i] + n_IR[i] - n_RS[i]

    # -- Trial Level (youngest age group) --
    update(Sc) <- Sc - n_ScIc
    update(Ptx) <- Ptx - n_PtxItx - n_PtxStx
    update(Stx) <- Stx + n_PtxStx - n_StxItx
    update(Ic) <- Ic + n_ScIc
    update(Itx) <- Itx + n_PtxItx + n_StxItx

    # -- Medically Attended Cases --
    update(I_ma[]) <- I[i] * p_ma[i]
    update(Ic_ma) <- Ic * p_ma[1]
    update(Itx_ma) <- Itx * p_ma[1]
    #assumption: vaccination does not impact proportion of cases that are 
    #medically attended, just the number of cases overall (which in turn lowers 
    #number of medically attended cases in protected group)
    
    # -- Cumulative Cases --
    update(TotalCases_pop[]) <- TotalCases_pop[i] + n_SI[i] + n_S2I[i] + n_PI[i]
    update(TotalCases_trial) <- TotalCases_trial + n_PtxItx + n_StxItx + n_ScIc
    update(TotalCases_popMA[]) <- TotalCases_pop[i] * p_ma[i]
    update(TotalCases_trialMA) <- TotalCases_trial * p_ma[1]
    
    # -- Population Size Check --
    update(n_pop) <- sum(S) + sum(S2) + sum(P) + sum(I) + sum(R)
    update(n_trial) <- Ptx + Stx + Sc + Itx + Ic
    
    # -- FoI Check --
    update(lambda_check[]) <- lambda[i]
    update(beta_check) <- beta
    
    # -- Trial Efficacy --
    risk_c <- (Ic + n_ScIc) / start_Sc
    risk_tx <- (Itx + n_PtxItx + n_StxItx) / start_Stx
    update(efficacy_measured) <- 1 - risk_tx / risk_c

    # ---- Transitions & Transition Rates ----
    
    # -- Population-level Transitions --
    n_SP[] <- Binomial(S[i], p_SP[i])
    n_PS[] <- Binomial(P[i], p_PS[i])
    
    n_SI[] <- Binomial(S[i], p_SI[i])
    n_S2I[] <- Binomial(S2[i], p_S2I[i])
    n_PI[] <- Binomial(P[i], p_PI[i])
    
    n_IR[] <- Binomial(I[i], p_IR[i])
    
    n_RS[] <- Binomial(R[i], p_RS[i])
    
    # -- Trial-level Transitions --
    trial_active <- time >= tau_start && time < tau_end
    n_ScIc <- if (trial_active) Binomial(Sc, p_SI[1]) else 0
    n_StxItx <- if (trial_active) Binomial(Stx, p_SI[1]) else 0
    n_PtxItx <- if (trial_active) Binomial(Ptx, p_PI[1]) else 0
    # Wane among those who remain infection-free this step.
    n_PtxStx <- if (trial_active) Binomial(Ptx - n_PtxItx, p_PS[1]) else 0

    # -- Transition Rates --
    p_SP[] <- 1 - exp(-rho[i] * dt)
    p_PS[] <- 1 - exp(-omega * dt)
    
    p_SI[] <- 1 - exp(-lambda[i] * dt)
    p_S2I[] <- 1 - exp(-lambda2[i] * dt)
    p_PI[] <- 1 - exp(-lambda_p[i] * dt)
    
    p_IR[] <- 1 - exp(-gamma * dt)
    p_RS[] <- 1 - exp(-delta * dt)
    
    # ---- User Defined Parameters ----
    
    # -- Population Parameters --
    start_S <- parameter()
    start_I <- parameter()
    start_R <- parameter()
    start_P <- parameter()
    
    # -- Trial Parameters -- 
    start_Sc <- parameter()
    start_Stx <- parameter()
    #tau <- trial_duration
    tau_start <- parameter() #trial start day (model burn in period)
    tau_end <- parameter() #trial end day (trial duration + model burn in period)
    
    # -- Contact Matrix --
    contacts <- parameter()
    
    # -- Drug Parameters -- 
    chi <- parameter() #drug efficacy (initial)
    omega <- parameter() # rate of complete loss of protection
    rho <- parameter() #prophylactic coverage rate
    
    # -- Infection Parameters -- 
    beta <- parameter() #infection rate (natural)
    gamma <- parameter() #recovery rate
    delta <- parameter() #re-susceptibility rate
    immunity <- parameter() #protective impact of a previous infection
    p_ma <- parameter() #proportion of infections that are medically attended
    
    # -- Seasonal Forcing --
    offset <- parameter() #offset for seasonal forcing
    alpha <- parameter() #amplitude for seasonal forcing
    
    # ---- Dimensions ----
    
    # -- Variables -- 
    n_age_groups <- parameter()
    
    # -- Dimensions --
    dim(S, S2, I, R, P, n_age) <- n_age_groups #for age stratification
    dim(start_S, start_I, start_R, start_P) <- n_age_groups #for age stratification
    dim(p_SI, p_S2I, p_SP,p_PS, p_PI, p_IR, p_RS) <- n_age_groups
    dim(lambda, lambda2, lambda_p, lambda_check, rho) <- n_age_groups
    dim(n_SI, n_S2I, n_SP, n_PS, n_PI, n_IR, n_RS) <- n_age_groups
    dim(I_ma, p_ma) <- n_age_groups
    dim(contacts, contacts_ij) <- c(n_age_groups, n_age_groups)
    dim(TotalCases_pop, TotalCases_popMA) <- n_age_groups
    
    # ---- Initial Conditions ----
    
    # -- Initial Compartment Values --
    initial(S[]) <- start_S[i]
    initial(S2[]) <- 0
    initial(R[]) <- start_R[i]
    initial(P[]) <- start_P[i]
    initial(I[]) <- start_I[i]
    
    # -- Initial Trial Compartment Values -- 
    initial(Sc) <- start_Sc
    # Keep the enrollment parameter name used by existing model inputs.
    initial(Ptx) <- start_Stx
    initial(Stx) <- 0
    initial(Ic) <- 0
    initial(Itx) <- 0
    
    # -- Medically Attended Cases --
    initial(I_ma[]) <- 0
    initial(Ic_ma) <- 0
    initial(Itx_ma) <- 0
    
    # -- Cumulative Cases --
    initial(TotalCases_pop[]) <- start_I[i]
    initial(TotalCases_trial) <- 0
    initial(TotalCases_popMA[]) <- 0
    initial(TotalCases_trialMA) <- 0
    
    # -- Population Size --
    initial(n_pop) <- sum(n_age)
    initial(n_trial) <- start_Sc + start_Stx
    
    # -- FoI Check --
    initial(lambda_check[]) <- 0
    initial(beta_check) <- 0
    
    # -- Trial Efficacy --
    initial(efficacy_measured) <- 0
    
    # ---- Calculations ----
    
    ## ---- Contact Matrix ----
    n_age[] <- start_S[i] + start_I[i] + start_P[i] + start_R[i]
    
    contacts_ij[, ] <- contacts[i, j] * (I[j]/n_age[j]) #overall contacts by age group
    
    ## ---- Seasonal Forcing ----
    seasonal_forcing <- 1 + alpha * cos(2*pi*(time-offset)/365)
    
    ## ---- Force of Infection ----
    lambda[] <- beta * seasonal_forcing * sum(contacts_ij[i, ])
    lambda2[] <- beta * immunity * seasonal_forcing * sum(contacts_ij[i, ]) #FoI for those in S2 (previously infected but not protected by drug)
    
    beta_p <- beta*(1-chi) #infection rate (protected)
    lambda_p[] <- beta_p * seasonal_forcing * sum(contacts_ij[i,])
    

  })
