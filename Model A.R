# Objective of Model A:
# This model computes the turnover of Nfil filaments, based on rate constants of assembly and disassembly at both ends.
# It considers an instantaneous nucleotide exchange in solution, so that only G-ATP bound actin monomers polymerize.
# It takes nucleotide hydrolysis and phosphate release in the filament into account

# Starts clock to evaluate runtime
start.time <- Sys.time()
t <- 0 # Clock

# Vector recording results
resultsfinal <- NULL

# Initial parameters to modify
actconc <- 2 # Total actin concentration (µM)
Fperc <- 0.925 # Fraction of actin polymerized (0-1)
Nacttot <- 2000 # Number of actin molecules
Nfil <- 1 # Number of filaments
nbsimu <- 1000000

# System parameters and constants
Na <- 6.023*10^23 # Avogadro number
Vol <- Nacttot/(Na*actconc*10^-6) # Volume of the sample (l)

# Initial molecular scale parameters calculated from the above ones (do not modify)
ltotfilinit <- ceiling(Fperc*Nacttot) # Initial total length of all filaments
ltotfil <- ltotfilinit # Total length of all filaments
GactT <- actconc*(1-Fperc) # G-ATP-actin concentration
GactD <- 0 # G-ADP-actin concentration
Nfilbd <- Nfil # Number of barbed ends with ADP-bound terminal subunit
Nfilbt <- Nfil-Nfilbd # Number of barbed ends with ATP-bound terminal subunit
Nfilbtp <- 0 # Number of barbed ends with ATP-Pi-bound terminal subunit
Nfilpd <- Nfil # Number of pointed ends with ADP-bound terminal subunit
Nfilpt <- Nfil-Nfilpd # Number of pointed ends with ATP-bound terminal subunit
Nfilptp <- 0 # Number of pointed ends with ATP-Pi-bound terminal subunit
NGactT <- Nacttot-ltotfil
NGactD <- 0
Nbreleased_ADP3 <- 0 # Number of ADP* released in solution after disassembly and recycling

# Rate constants of actin monomer association and dissociation at both filament ends
kpbt <- 11.6 # µM-1.s-1 (default: 11.6 µM-1.s-1)
kppt <- 1.3 # µM-1.s-1 (default: 1.3 µM-1.s-1)
kpbd <- 3.8 # µM-1.s-1 (default: 3.8 µM-1.s-1)
kppd <- 0.16 # µM-1.s-1 (default: 0.16 µM-1.s-1)
kmbt <- 1.4 # s-1 (default: 1.4 s-1)
kmbtp <- 0.8 # s-1 (default: 0.8 s-1)
kmbd <- 7.2 # s-1 (default: 7.2 s-1)
kmpt <- 0.8 # s-1 (default: 0.8 s-1)
kmptp <- 0.27 # s-1 (default: 0.27 s-1)
kmpd <- 0.27 # s-1 (default: 0.27 s-1)

# Rate constants of nucleotide exchange or hydrolysis
khyd <- 0.3 # Rate of ATP hydrolysis in the filament (s-1) (default: 0.3 s-1)
kpr <- 0.006 # Rate of phosphate release from the filaments (s-1) (default: 0.006 s-1)
kGex <- 0.03 # Rate of spontaneous nucleotide exchange on G-actin (s-1) (default: 0.03 s-1)

# Number of polymerization or depolymerization or hydrolysis events
Npolbt <- 0 # Number of G-ATP additions at barbed ends
Npolpt <- 0 # Number of G-ATP additions at pointed ends
Npolbd <- 0 # Number of G-ADP additions at barbed ends
Npolpd <- 0 # Number of G-ADP additions at pointed ends
Ndepolbt <- 0 # Number of ATP-subunit dissociations from barbed ends
Ndepolbtp <- 0 # Number of ATP-Pi-subunit dissociations from barbed ends
Ndepolbd <- 0 # Number of ADP-subunit dissociations from barbed ends
Ndepolpt <- 0 # Number of ATP-subunit dissociations from pointed ends
Ndepolptp <- 0 # Number of ATP-Pi-subunit dissociations from pointed ends
Ndepolpd <- 0 # Number of ADP-subunit dissociations from pointed ends
Nhydro <- 0
Nphosr <- 0

# fil is a vector recording the nucleotide state of all filaments, recorded one after the other
# barbed ends on lower numbers than pointed ends
# fil is 1 if ATP, 2 if ADP-Pi, 3 if ADP-prebound (ie.ADP*), 4 if ADP after hydrolysis
# We consider that pre-polymerized actin is all ADP
fil <- NULL
for (i in 1:ltotfil) {fil[i] <- 3}

# filnum is the number of the filament along fil
filnum <- NULL
for (i in 1:ltotfil) {filnum[i] <- ceiling(i/(ltotfil/Nfil))}

# MAIN LOOP
for (i in 1:nbsimu) {
  # Calculate the new transition rates. We consider that nucleotide exchange in solution is instantaneous, so that only ATP-bound actin monomers are added
  rpolbt <- kpbt*GactT*Nfil # G-ATP addition at barbed ends
  rpolpt <- kppt*GactT*Nfil # G-ATP addition at pointed ends
  rpolbd <- kpbd*GactD*Nfil # G-ADP addition at barbed ends
  rpolpd <- kppd*GactD*Nfil # G-ADP addition at pointed ends
  rdepolbt <- kmbt*Nfilbt # ATP-subunit dissociation from barbed ends
  rdepolbtp <- kmbtp*Nfilbtp # ATP-Pi-subunit dissociation from barbed ends
  rdepolbd <- kmbd*Nfilbd # ADP-subunit dissociation from barbed ends
  rdepolpt <- kmpt*Nfilpt # ATP-subunit dissociation from pointed ends
  rdepolptp <- kmptp*Nfilptp # ATP-Pi-subunit dissociation from pointed ends
  rdepolpd <- kmpd*Nfilpd # ADP-subunit dissociation from pointed ends
  
  # Calculate the sum of the transition rates          
  r0<-rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp+rdepolbd+rdepolpt+rdepolptp+rdepolpd
  
  # Pick a random number to choose among the possible events: 
  event<-runif(1,0,r0)
  
  # First case: Event is a G-ATP barbed end polymerization
  if (event<rpolbt) {
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the barbed end of this filament is located
    for (j in 1:ltotfil) {
      if (filnum[j]==pickfil) {filpos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    for (j in ltotfil:filpos) {
      fil[j+1] <- fil[j]
      filnum[j+1] <- filnum[j]
    }
    # Adds new subunit and updates parameters
    fil[filpos] <- 1
    Npolbt <- Npolbt+1
    GactT <- GactT - 10^6/(Na*Vol)
    ltotfil <- ltotfil+1
    NGactT <- NGactT-1
  }
  
  # Second case: Event is a G-ATP pointed end polymerization
  if ((event>=rpolbt)&(event<rpolbt+rpolpt)) {
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the pointed end of this filament is located
    for (j in ltotfil:1) {
      if (filnum[j]==pickfil) {filpos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    if (filpos!=ltotfil){
    for (j in ltotfil:(filpos+1)) {
      fil[j+1] <- fil[j]
      filnum[j+1] <- filnum[j]
    }}
    # Adds new subunit and updates parameters
    fil[filpos+1] <- 1
    filnum[filpos+1] <- pickfil
    Npolpt <- Npolpt+1
    GactT <- GactT - 10^6/(Na*Vol)
    ltotfil <- ltotfil+1
    NGactT <- NGactT-1
  }
  
  # Third case: Event is a G-ADP barbed end polymerization
  if ((event>=rpolbt+rpolpt)&(event<rpolbt+rpolpt+rpolbd)) {
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the barbed end of this filament is located
    for (j in 1:ltotfil) {
      if (filnum[j]==pickfil) {filpos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    for (j in ltotfil:filpos) {
      fil[j+1] <- fil[j]
      filnum[j+1] <- filnum[j]
    }
    # Adds new subunit and updates parameters
    fil[filpos] <- 4
    Npolbd <- Npolbd+1
    GactD <- GactD - 10^6/(Na*Vol)
    ltotfil <- ltotfil+1
    NGactD <- NGactD-1
  }
  
  # Forth case: Event is a G-ADP pointed end polymerization
  if ((event>=rpolbt+rpolpt+rpolbd)&(event<rpolbt+rpolpt+rpolbd+rpolpd)) {
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the pointed end of this filament is located
    for (j in ltotfil:1) {
      if (filnum[j]==pickfil) {filpos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    if (filpos!=ltotfil){
      for (j in ltotfil:(filpos+1)) {
        fil[j+1] <- fil[j]
        filnum[j+1] <- filnum[j]
      }}
    # Adds new subunit and updates parameters
    fil[filpos+1] <- 4
    filnum[filpos+1] <- pickfil
    Npolpd <- Npolpd+1
    GactD <- GactD - 10^6/(Na*Vol)
    ltotfil <- ltotfil+1
    NGactD <- NGactD-1
  }
  
  # Fifth case: Event is an ATP-subunit barbed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt)) {
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilbt))
    # Finds where the ATP-bound barbed end of this filament is located
    pickfiltem <- 0
    if (fil[1]==1) {pickfiltem <- pickfiltem+1}
    if ((fil[1]==1)&(pickfil==1)) {filpos <- 1}
    if ((fil[1]!=1)|(pickfil!=1)) {
          for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&(fil[j]==1)) {pickfiltem <- pickfiltem+1}
                                if (pickfiltem==pickfil) {filpos <- j}
                                if (pickfiltem==pickfil) break}}
    # Shifts positions for the subunit to be removed
    if (filpos!=ltotfil) {for (j in filpos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                                        filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolbt <- Ndepolbt+1
    GactT <- GactT + 10^6/(Na*Vol)
    ltotfil <- ltotfil-1
    NGactT <- NGactT+1
  }

  # Sixth case: Event is an ADP-Pi-subunit barbed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp)) {
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilbtp))
    # Finds where the ADP-bound barbed end of this filament is located
    pickfiltem <- 0
    if (fil[1]==2) {pickfiltem <- pickfiltem+1}
    if ((fil[1]==2)&(pickfil==1)) {filpos <- 1}
    if ((fil[1]!=2)|(pickfil!=1)) {
        for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&(fil[j]==2)) {pickfiltem <- pickfiltem+1}
                              if (pickfiltem==pickfil) {filpos <- j}
                              if (pickfiltem==pickfil) break}}
    # Shifts positions to for the subunit to be removed
    if (filpos!=ltotfil) {for (j in filpos:(ltotfil-1)) {fil[j] <- fil[j+1]
    filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolbtp <- Ndepolbtp+1
    GactD <- GactD + 10^6/(Na*Vol)
    ltotfil <- ltotfil-1
    NGactD <- NGactD+1
  }
  
    # Seventh case: Event is an ADP-subunit barbed end depolymerization
    if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp+rdepolbd)) {
      # Chooses randomly which filament will be depolymerizing
      pickfil <- ceiling(runif(1,0,Nfilbd))
      # Finds where the ADP-bound barbed end of this filament is located
      pickfiltem <- 0
      if (fil[1]>=3) {pickfiltem <- pickfiltem+1}
      if ((fil[1]>=3)&(pickfil==1)) {filpos <- 1}
      if ((fil[1]<=2)|(pickfil!=1)) {
            for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&(fil[j]>=3)) {pickfiltem <- pickfiltem+1}
                                if (pickfiltem==pickfil) {filpos <- j}
                                if (pickfiltem==pickfil) break}}
      # Shifts positions to for the subunit to be removed
      if (filpos!=ltotfil) {for (j in filpos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                                          filnum[j] <- filnum[j+1]}}
      # Remove subunit and updates parameters
      fil <- fil[-ltotfil]
      filnum <- filnum[-ltotfil]
      Ndepolbd <- Ndepolbd+1
      GactD <- GactD + 10^6/(Na*Vol)
      ltotfil <- ltotfil-1
      NGactD <- NGactD+1
    }
  
  # Eigth case: Event is an ATP-subunit pointed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp+rdepolbd)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp+rdepolbd+rdepolpt)) {
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilpt))
    # Finds where the ATP-bound pointed end of this filament is located
    pickfiltem <- Nfilpt
    if (fil[ltotfil]==1) {pickfiltem <- pickfiltem-1}
    if ((fil[ltotfil]==1)&(pickfil==Nfilpt)) {filpos <- ltotfil}
    if ((fil[ltotfil]!=1)|(pickfil!=Nfilpt)) {
                for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]==1)) {if (pickfiltem==pickfil) {filpos <- j}
                                                                                                              pickfiltem <- pickfiltem-1}}
      # Shifts positions to for the subunit to be removed
      for (j in filpos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                    filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolpt <- Ndepolpt+1
    GactT <- GactT + 10^6/(Na*Vol)
    ltotfil <- ltotfil-1
    NGactT <- NGactT+1
  }

  # Ninth case: Event is an ADP-Pi-subunit pointed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp+rdepolbd+rdepolpt)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp+rdepolbd+rdepolpt+rdepolptp)) {
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilptp))
    # Finds where the ADP-bound barbed end of this filament is located
    pickfiltem <- Nfilptp
    if (fil[ltotfil]==2) {pickfiltem <- pickfiltem-1}
    if ((fil[ltotfil]==2)&(pickfil==Nfilptp)) {filpos <- ltotfil}
    if ((fil[ltotfil]!=2)|(pickfil!=Nfilptp)) {
            for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]==2)) {if (pickfiltem==pickfil) {filpos <- j}
                                                                                                          pickfiltem <- pickfiltem-1}}
      # Shifts positions to for the subunit to be removed
      for (j in filpos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                    filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolptp <- Ndepolptp+1
    GactD <- GactD + 10^6/(Na*Vol)
    ltotfil <- ltotfil-1
    NGactD <- NGactD+1
  }
      
    # Tenth case: Event is an ADP-subunit pointed end depolymerization
    if (event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbtp+rdepolbd+rdepolpt+rdepolptp) {
      # Chooses randomly which filament will be depolymerizing
      pickfil <- ceiling(runif(1,0,Nfilpd))
      # Finds where the ADP-bound pointed end of this filament is located
      pickfiltem <- Nfilpd
      if (fil[ltotfil]>=3) {pickfiltem <- pickfiltem-1}
      if ((fil[ltotfil]>=3)&(pickfil==Nfilpd)) {filpos <- ltotfil}
      if ((fil[ltotfil]<=2)|(pickfil!=Nfilpd)) {
                for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]>=3)) {if (pickfiltem==pickfil) {filpos <- j}
                                                                                                              pickfiltem <- pickfiltem-1}}
        # Shifts positions to for the subunit to be removed
        for (j in filpos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                      filnum[j] <- filnum[j+1]}}
      # Remove subunit and updates parameters
      fil <- fil[-ltotfil]
      filnum <- filnum[-ltotfil]
      Ndepolpd <- Ndepolpd+1
      GactD <- GactD + 10^6/(Na*Vol)
      ltotfil <- ltotfil-1
      NGactD <- NGactD+1
    }
      
  # Get a random number between 0 and 1 and update the time to t+dt
  u<-runif(1,0,1)
  dt<-(-log(u)/r0)
  t<-t+dt
  
  # Proceed to random nucleotide hydrolysis in the filaments
  # tau is the characteristic time of hydrolysis
  tau <- 1/khyd
  # probahydro is the probability that a subunit is hydrolyzed during dt
  probahydro <- 1-exp(-(dt/tau))
  # Random hydrolysis along the filament
  for (j in 1:ltotfil) {
    if (fil[j]==1) {uhydro <- runif(1,0,1)
                    if (uhydro < probahydro) {fil[j] <- 2
                                              Nhydro <- Nhydro+1}}}
  
  # Proceed to random phosphate release from the filaments
  # tau2 is the characteristic time of hydrolysis
  tau2 <- 1/kpr
  # probarelease is the probability that a phosphate is released during dt
  probarelease <- 1-exp(-(dt/tau2))
  # Random hydrolysis along the filament
  for (j in 1:ltotfil) {
      if (fil[j]==2) {urelease <- runif(1,0,1)
                    if (urelease < probarelease) {fil[j] <- 4
                                                Nphosr <- Nphosr+1}}}
  
  # Total number of ADP* which have left the filament from the beginning of the experiment
  NADPsfil <- 0
  for (m in 1:ltotfil) {if (fil[m]==3) {NADPsfil <- NADPsfil+1}}
  # Number of ADP* still bound to G-actin
  NGactD3 <- ltotfilinit-NADPsfil-Nbreleased_ADP3
  
  # Proceed to random nucleotide exchange on actin monomers
  # tau3 is the characteristic time of nucleotide exchange
  tau3 <- 1/kGex
  # probaGex is the probability that an actin monomer bound to ADP exchange for ATP during dt
  probaGex <- 1-exp(-(dt/tau3))
  # A binomial law tells the probability that NGactD exchange a nucleotide within dt
  resbinomial <- rbinom(1, NGactD, probaGex)
  resbinomial_3 <- rbinom(1, NGactD3, probaGex)
  NGactD <- NGactD-resbinomial
  NGactT <- NGactT+resbinomial
  GactT <- NGactT/(Na*Vol*10^-6)
  GactD <- NGactD/(Na*Vol*10^-6)
  
  # Total number of pre-bound ADP released from monomer in solution
  Nbreleased_ADP3 <- Nbreleased_ADP3+resbinomial_3
  # Total number of pre-bound ADP which have gone from F- to released in solution
  NADPsfil_tot <- ltotfilinit-Nbreleased_ADP3
  
  # Checks new configuration
  Nfilbefore <- Nfil # Number of filaments in the previous configuration
  Nfilbt <- 0
  Nfilbtp <- 0
  Nfilbd <- 0 
  Nfilpt <- 0
  Nfilptp <- 0
  Nfilpd <- 0
  if (fil[1]==1) {Nfilbt <- 1}
  if (fil[1]==2) {Nfilbtp <- 1}
  if (fil[1]>=3) {Nfilbd <- 1}
  for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&(fil[j]==1)) {Nfilbt <- Nfilbt+1}
                        if ((filnum[j-1]!=filnum[j])&(fil[j]==2)) {Nfilbtp <- Nfilbtp+1}
                        if ((filnum[j-1]!=filnum[j])&(fil[j]>=3)) {Nfilbd <- Nfilbd+1}}
  if (fil[ltotfil]==1) {Nfilpt <- 1}
  if (fil[ltotfil]==2) {Nfilptp <- 1}
  if (fil[ltotfil]>=3) {Nfilpd <- 1}
  for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]==1)) {Nfilpt <- Nfilpt+1}
                            if ((filnum[j]!=filnum[j+1])&(fil[j]==2)) {Nfilptp <- Nfilptp+1}
                            if ((filnum[j]!=filnum[j+1])&(fil[j]>=3)) {Nfilpd <- Nfilpd+1}}
  Nfil <- Nfilbt + Nfilbtp + Nfilbd
  
  # Renumber filnum in case 1 filament disappeared
  if (Nfilbefore!=Nfil) {
        filnumtem <- 1
        for (j in 2:ltotfil) {if (filnum[j-1]==filnum[j]) {filnum[j-1] <- filnumtem
                                                          } else {filnum[j-1] <- filnumtem
                                                          filnumtem <- filnumtem+1}}
        filnum[ltotfil] <- filnumtem}
  
  # Recording results
  if ((floor((i-1)/100)==(i-1)/100)) {
    print(i)
    print (NADPsfil_tot)
    exportres <- c(t,NADPsfil_tot)
    resultsfinal <- rbind(resultsfinal,exportres)}
}

 plot(resultsfinal[,1],resultsfinal[,2])
 write.csv(resultsfinal, "~//Desktop//repos//newdata.csv", row.names=FALSE)

# Runtime evaluation
end.time <- Sys.time()
time.taken <- end.time - start.time
print(time.taken)