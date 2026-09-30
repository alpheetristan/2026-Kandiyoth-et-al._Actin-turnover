# Objective of model B:
# This model computes the turnover of Nfil filaments of same lengths.
# The model is based on rate constants of assembly/disassembly at both ends, and cofilin binding cooperativity.
# It considers free or cofilin-bound actin monomer nucleotide exchange in solution.
# It takes nucleotide hydrolysis and phosphate release in the filament into account.
# It takes into account severing at the pointed end of ADF/cofilin clusters, once clusters reach a given size

# Simplifying assumptions:
# 1/ Cofilin binds only to ADP-actin subunits, both in G- and F-form. It detaches automatically after nucleotide exchange on G-actin.
# 2/ Actin monomers polymerize with or without cofilin-bound, but they detach automatically from actin at polymerization.

# Starts clock to evaluate runtime
start.time <- Sys.time()
t <- 0 # Clock

# Vector recording final results
resultsfinal <- NULL

#'* Initial parameters to modify *
acttotconc <- 2 # Total actin concentration (µM)
coftotconc <- 2 # Total ADF/cofilin concentration (µM)
Fperc <- 0.925 # Fraction of actin polymerized (0-1)
Nacttot <- 500 # Number of actin molecules (between 10^4 and 10^5 for fast calculation)
Nfil <- 1 # Number of filaments
nbsimu <- 3000000

# System parameters and constants
Na <- 6.023*10^23 # Avogadro number
Vol <- Nacttot/(Na*acttotconc*10^-6) # Volume of the sample (l)

# Initial molecular scale parameters calculated from the above ones (do not modify)
ltotfilinit <- ceiling(Fperc*Nacttot) # Initial total length of all filaments
ltotfil <- ltotfilinit # Total length of all filaments
Ncoftot <- Nacttot*(coftotconc/acttotconc) # Number of ADF/cofilin molecules
NGactT <- Nacttot-ltotfil # Number of ATP-bound actin monomers
NGactD <- 0 # Total number of ADP-bound actin monomers
Nfilbd <- Nfil # Number of barbed ends with ADP-bound terminal subunit
Nfilbt <- Nfil-Nfilbd # Number of barbed ends with ATP-bound terminal subunit
Nfilbdp <- 0 # Number of barbed ends with ATP-Pi-bound terminal subunit
Nfilpd <- Nfil # Number of pointed ends with ADP-bound terminal subunit
Nfilpt <- Nfil-Nfilpd # Number of pointed ends with ATP-bound terminal subunit
Nfilpdp <- 0 # Number of pointed ends with ATP-Pi-bound terminal subunit
Nfilbdcof <- 0 # Number of barbed ends with ADP- and cofilin-bound terminal subunit
Nfilpdcof <- 0 # Number of pointed ends with ADP- and cofilin-bound terminal subunit
Ncof_free <- Ncoftot # Number of cofilin molecules free in solution (not bound to G or F)
Nbreleased_ADP3 <- 0 # Number of ADP* released in solution after disassembly and recycling
Nsever <- 0 # Number of severing events

# Calculate initial cofilin and actin monomer concentrations
if (Ncoftot!=0) {cofconc_free <- coftotconc*Ncof_free/Ncoftot} else {cofconc_free <- 0} # Concentration of cofilin free in solution (not bound to G or F)
GactT <- acttotconc*NGactT/Nacttot # Concentration of ATP-bound actin monomers (bound to cofilin or not)
GactD <- acttotconc*NGactD/Nacttot # Concentration of ADP-bound actin monomers (bound to cofilin or not)

# Rate constants of actin monomer association and dissociation at both filament ends
kpbt <- 11.6 # µM-1.s-1 (default: 11.6 µM-1.s-1)
kppt <- 1.3 # µM-1.s-1 (default: 1.3 µM-1.s-1)
kpbd <- 3.8 # µM-1.s-1 (default: 3.8 µM-1.s-1)
kppd <- 0.16 # µM-1.s-1 (default: 0.16 µM-1.s-1)
kmbt <- 1.4 # s-1 (default: 1.4 s-1)
kmbdp <- 0.8 # s-1 (default: 0.8 s-1)
kmbd <- 7.2 # s-1 (default: 7.2 s-1)
kmpt <- 0.8 # s-1 (default: 0.8 s-1)
kmpdp <- 0.27 # s-1 (default: 0.27 s-1)
kmpd <- 0.27 # s-1 (default: 0.27 s-1)
kmbdcof <- 4 # s-1 (default: 4 s-1)
kmpdcof <- 2 # s-1 (default: 2 s-1)

# Rate constants of nucleotide exchange or hydrolysis
khyd <- 0.3 # Rate of ATP hydrolysis in the filament (s-1) (default: 0.3 s-1)
kpr <- 0.006 # Rate of phosphate release from the filaments (s-1) (default: 0.006 s-1)
kGex <- 0.03 # Rate of spontaneous nucleotide exchange on G-actin (s-1) (default: 0.03 s-1)
kGexcof <- 0.0006 # Rate of nucleotide exchange of G-actin-cofilin (s-1) (default: 0.0006 s-1)

KdcofGd <- 0.1 # Affinity ADF/cofilin for G-ADP actin (µM) (default: 0.1 µM)
kpcofFd <- 0.063 # Association rate constant of ADF/cofilin for F-ADP actin (µM-1.s-1) (default: 0.063 µM-1.s-1)
kmcofFd <- 0.44 # Dissociation rate constant of ADF/cofilin for F-ADP actin (s-1) (default: 0.44 s-1)
kcofcoop <- 10 # Cooperativity parameter for ADF/cofilin binding to F-actin (default: 10)

ksever <- 0.003 # Rate of severing at a cofilin/bare interface (default: 0.003 s-1)


# fil is a vector recording the binding of cofilin and the nucleotide state of all filaments, recorded consecutively
# barbed ends on lower fil positions than pointed ends
# fil is 1 if ATP, 2 if ADP-Pi, 3 if ADP-prebound (ADP*), 4 if ADP after hydrolysis, 13 is ADP-prebound (ADP*) with cofilin, 14 if ADP after hydrolysis with cofilin
# We consider that pre-polymerized actin is all ADP with no cofilin bound (ie. state 3)
fil <- NULL
for (i in 1:ltotfil) {fil[i] <- 3}

# filnum is the number of the filament along fil
filnum <- NULL
for (i in 1:ltotfil) {filnum[i] <- ceiling(i/(ltotfil/Nfil))}


# Number of sites of each type
Ncofbindnoncoop <- ltotfil # Number of sites available for non cooperative binding
Ncofbindcoop1 <- 0 # Number of sites available for single cooperative binding (= 0 at the beginning)
Ncofbindcoop2 <- 0 # Number of sites available for double cooperative binding (= 0 at the beginning)
Ncofunbindnoncoop <- 0 # Number of sites available for non cooperative unbinding (= 0 at the beginning)
Ncofunbindcoop1 <- 0 # Number of sites available for single cooperative unbinding (= 0 at the beginning)
Ncofunbindcoop2 <- 0 # Number of sites available for double cooperative unbinding (= 0 at the beginning)

# The following vectors record positions
# filbindnoncoop is a vector recording the Nactbindnoncoop positions available along fil for non cooperative binding
# (at time zero, some values are removed so that tropomyosin can't overlap between two filaments)
filcofbindnoncoop<-NULL
for (i in 1:ltotfil) {filcofbindnoncoop[i] <- i}
# filbindcoop1 is a vector recording the positions available along fil for single cooperative binding
filcofbindcoop1<-NULL
# filbindcoop2 is a vector recording the positions available along fil for double cooperative binding
filcofbindcoop2<-NULL
# filunbindnoncoop is a vector recording the positions available along fil for non cooperative unbinding
filcofunbindnoncoop<-NULL
# filunbindcoop1 is a vector recording the positions available along fil for single cooperative unbinding
filcofunbindcoop1<-NULL
# filunbindcoop2 is a vector recording the positions available along fil for double cooperative unbinding
filcofunbindcoop2<-NULL

# Number of polymerization or depolymerization or hydrolysis events
Npolbt <- 0 # Number of G-ATP additions at barbed ends
Npolpt <- 0 # Number of G-ATP additions at pointed ends
Npolbd <- 0 # Number of G-ADP additions at barbed ends
Npolpd <- 0 # Number of G-ADP additions at pointed ends
Ndepolbt <- 0 # Number of ATP-subunit dissociations from barbed ends
Ndepolbdp <- 0 # Number of ATP-Pi-subunit dissociations from barbed ends
Ndepolbd <- 0 # Number of ADP-subunit dissociations from barbed ends
Ndepolpt <- 0 # Number of ATP-subunit dissociations from pointed ends
Ndepolpdp <- 0 # Number of ATP-Pi-subunit dissociations from pointed ends
Ndepolpd <- 0 # Number of ADP-subunit dissociations from pointed ends
Ndepolbdcof <- 0 # Number of cofilin-bound ADP-subunit dissociations from barbed ends
Ndepolpdcof <- 0 # Number of cofilin-bound ADP-subunit dissociations from pointed ends
Nhydro <- 0
Nphosr <- 0

# Counting of the different types of events
Nbcofbindnoncoop <- 0 # Non cooperative binding event
Nbcofbindcoop1 <- 0 # Single cooperative binding event
Nbcofbindcoop2 <- 0 # Double cooperative binding event
Nbcofunbindnoncoop <- 0 # Non cooperative unbinding event
Nbcofunbindcoop1 <- 0 # Single cooperative unbinding event
Nbcofunbindcoop2 <- 0 # Double cooperative unbinding event


# MAIN LOOP
for (i in 1:nbsimu) {
  
  # Runs this part of the loop as long as fil is longer than 2. Once fil has disappeared, the program only continues with nucleotide exchange on monomers.
  if (length(fil)>2) {
  
  # Check that all sites are listed properly
  temcheck <- sum(fil==1)+sum(fil==2)+Ncofunbindnoncoop+Ncofunbindcoop1+Ncofunbindcoop2+Ncofbindnoncoop+Ncofbindcoop1+Ncofbindcoop2
  if(length(fil)!=temcheck) {print('error in site recording')
    cat ("Press [enter] to continue")
    line <- readline()}
  
  # Calculate the new transition rates.
  rpolbt <- kpbt*GactT*Nfil # G-ATP addition at barbed ends
  rpolpt <- kppt*GactT*Nfil # G-ATP addition at pointed ends
  rpolbd <- kpbd*GactD*Nfil # G-ADP addition at barbed ends
  rpolpd <- kppd*GactD*Nfil # G-ADP addition at pointed ends
  rdepolbt <- kmbt*Nfilbt # ATP-subunit dissociation from barbed ends
  rdepolbdp <- kmbdp*Nfilbdp # ATP-Pi-subunit dissociation from barbed ends
  rdepolbd <- kmbd*Nfilbd # ADP-subunit dissociation from barbed ends
  rdepolpt <- kmpt*Nfilpt # ATP-subunit dissociation from pointed ends
  rdepolpdp <- kmpdp*Nfilpdp # ATP-Pi-subunit dissociation from pointed ends
  rdepolpd <- kmpd*Nfilpd # ADP-subunit dissociation from pointed ends
  rcofbindnoncoop <- kpcofFd*Ncofbindnoncoop*cofconc_free # cofilin binding non cooperatively
  rcofbindcoop1 <- kpcofFd*kcofcoop*Ncofbindcoop1*cofconc_free # cofilin binding single cooperativity
  rcofbindcoop2 <- kpcofFd*kcofcoop*kcofcoop*Ncofbindcoop2*cofconc_free # cofilin binding double cooperativity
  rcofunbindnoncoop <- kmcofFd*Ncofunbindnoncoop # cofilin unbinding non cooperatively
  rcofunbindcoop1 <- kmcofFd/kcofcoop*Ncofunbindcoop1 # cofilin unbinding single cooperativity
  rcofunbindcoop2 <- kmcofFd/kcofcoop/kcofcoop*Ncofunbindcoop2 # cofilin unbinding double cooperativity
  rdepolbdcof <- kmbdcof*Nfilbdcof # ADP-subunit dissociation from barbed ends
  rdepolpdcof <- kmpdcof*Nfilpdcof # ADP-subunit dissociation from pointed ends
  
  # Calculate the sum of the transition rates       
  r0<-rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop+rcofunbindcoop1+rcofunbindcoop2+rdepolbdcof+rdepolpdcof
  
  # Pick a random number to choose among the possible events: 
  event<-runif(1,0,r0)
  
  # First case: Event is a G-ATP barbed end polymerization
  if (event<rpolbt) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 1
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the barbed end of this filament is located
    for (j in 1:ltotfil) {
      if (filnum[j]==pickfil) {pos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    for (j in ltotfil:pos) {
      fil[j+1] <- fil[j]
      filnum[j+1] <- filnum[j]
    }
    # Adds new subunit and updates parameters
    fil[pos] <- 1
    Npolbt <- Npolbt+1
    ltotfil <- ltotfil+1
    NGactT <- NGactT-1
  }
  
  # Second case: Event is a G-ATP pointed end polymerization
  if ((event>=rpolbt)&(event<rpolbt+rpolpt)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 2
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the pointed end of this filament is located
    for (j in ltotfil:1) {
      if (filnum[j]==pickfil) {pos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    if (pos!=ltotfil){
    for (j in ltotfil:(pos+1)) {
      fil[j+1] <- fil[j]
      filnum[j+1] <- filnum[j]
    }}
    # Adds new subunit and updates parameters
    fil[pos+1] <- 1
    filnum[pos+1] <- pickfil
    Npolpt <- Npolpt+1
    ltotfil <- ltotfil+1
    NGactT <- NGactT-1
  }
  
  # Third case: Event is a G-ADP barbed end polymerization
  if ((event>=rpolbt+rpolpt)&(event<rpolbt+rpolpt+rpolbd)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 1
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the barbed end of this filament is located
    for (j in 1:ltotfil) {
      if (filnum[j]==pickfil) {pos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    for (j in ltotfil:pos) {
      fil[j+1] <- fil[j]
      filnum[j+1] <- filnum[j]
    }
    # Adds new subunit and updates parameters
    fil[pos] <- 4
    Npolbd <- Npolbd+1
    ltotfil <- ltotfil+1
    NGactD <- NGactD-1
  }
  
  # Forth case: Event is a G-ADP pointed end polymerization
  if ((event>=rpolbt+rpolpt+rpolbd)&(event<rpolbt+rpolpt+rpolbd+rpolpd)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 2
    # Chooses randomly which filament will be polymerizing
    pickfil <- ceiling(runif(1,0,Nfil))
    # Finds where the pointed end of this filament is located
    for (j in ltotfil:1) {
      if (filnum[j]==pickfil) {pos <- j}
      if (filnum[j]==pickfil) break
    }
    # Shifts positions to account for the new subunit to be integrated
    if (pos!=ltotfil){
      for (j in ltotfil:(pos+1)) {
        fil[j+1] <- fil[j]
        filnum[j+1] <- filnum[j]
      }}
    # Adds new subunit and updates parameters
    fil[pos+1] <- 4
    filnum[pos+1] <- pickfil
    Npolpd <- Npolpd+1
    ltotfil <- ltotfil+1
    NGactD <- NGactD-1
  }
  
  # Fifth case: Event is an ATP-subunit barbed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 3
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilbt))
    # Finds where the ATP-bound barbed end of this filament is located
    pickfiltem <- 0
    if (fil[1]==1) {pickfiltem <- pickfiltem+1}
    if ((fil[1]==1)&(pickfil==1)) {pos <- 1}
    if ((fil[1]!=1)|(pickfil!=1)) {
          for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&(fil[j]==1)) {pickfiltem <- pickfiltem+1}
                                if (pickfiltem==pickfil) {pos <- j}
                                if (pickfiltem==pickfil) break}}
    # Shifts positions for the subunit to be removed
    if (pos!=ltotfil) {for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                                        filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolbt <- Ndepolbt+1
    ltotfil <- ltotfil-1
    NGactT <- NGactT+1
  }

  # Sixth case: Event is an ADP-Pi-subunit barbed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 3
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilbdp))
    # Finds where the ADP-bound barbed end of this filament is located
    pickfiltem <- 0
    if (fil[1]==2) {pickfiltem <- pickfiltem+1}
    if ((fil[1]==2)&(pickfil==1)) {pos <- 1}
    if ((fil[1]!=2)|(pickfil!=1)) {
        for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&(fil[j]==2)) {pickfiltem <- pickfiltem+1}
                              if (pickfiltem==pickfil) {pos <- j}
                              if (pickfiltem==pickfil) break}}
    # Shifts positions to for the subunit to be removed
    if (pos!=ltotfil) {for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                                  filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolbdp <- Ndepolbdp+1
    ltotfil <- ltotfil-1
    NGactD <- NGactD+1
  }
  
  # Seventh case: Event is an ADP-subunit barbed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd)) {
      # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
      casetype <- 3
      # Chooses randomly which filament will be depolymerizing
      pickfil <- ceiling(runif(1,0,Nfilbd))
      # Finds where the ADP-bound barbed end of this filament is located
      pickfiltem <- 0
      if ((fil[1]==3)|(fil[1]==4)) {pickfiltem <- pickfiltem+1}
      if (((fil[1]==3)|(fil[1]==4))&(pickfil==1)) {pos <- 1}
      if (((fil[1]!=3)&(fil[1]!=4))|(pickfil!=1)) {
            for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&((fil[j]==3)|(fil[j]==4))) {pickfiltem <- pickfiltem+1}
                                 if (pickfiltem==pickfil) {pos <- j}
                                 if (pickfiltem==pickfil) break}}
      # Shifts positions to for the subunit to be removed
      if (pos!=ltotfil) {for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                                    filnum[j] <- filnum[j+1]}}
      # Remove subunit and updates parameters
      fil <- fil[-ltotfil]
      filnum <- filnum[-ltotfil]
      Ndepolbd <- Ndepolbd+1
      ltotfil <- ltotfil-1
      NGactD <- NGactD+1
    }
  
  # Eigth case: Event is an ATP-subunit pointed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 4
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilpt))
    # Finds where the ATP-bound pointed end of this filament is located
    pickfiltem <- Nfilpt
    if (fil[ltotfil]==1) {pickfiltem <- pickfiltem-1}
    if ((fil[ltotfil]==1)&(pickfil==Nfilpt)) {pos <- ltotfil}
    if ((fil[ltotfil]!=1)|(pickfil!=Nfilpt)) {
                for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]==1)) {if (pickfiltem==pickfil) {pos <- j}
                                                                                                              pickfiltem <- pickfiltem-1}}
      # Shifts positions to for the subunit to be removed
      for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                    filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolpt <- Ndepolpt+1
    ltotfil <- ltotfil-1
    NGactT <- NGactT+1
  }

  # Ninth case: Event is an ADP-Pi-subunit pointed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 4
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilpdp))
    # Finds where the ADP-bound barbed end of this filament is located
    pickfiltem <- Nfilpdp
    if (fil[ltotfil]==2) {pickfiltem <- pickfiltem-1}
    if ((fil[ltotfil]==2)&(pickfil==Nfilpdp)) {pos <- ltotfil}
    if ((fil[ltotfil]!=2)|(pickfil!=Nfilpdp)) {
            for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]==2)) {if (pickfiltem==pickfil) {pos <- j}
                                                                                                          pickfiltem <- pickfiltem-1}}
      # Shifts positions to for the subunit to be removed
      for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                    filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolpdp <- Ndepolpdp+1
    ltotfil <- ltotfil-1
    NGactD <- NGactD+1
  }
      
  # Tenth case: Event is an ADP-subunit pointed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd)) {
      # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
      casetype <- 4
      # Chooses randomly which filament will be depolymerizing
      pickfil <- ceiling(runif(1,0,Nfilpd))
      # Finds where the ADP-bound pointed end of this filament is located
      pickfiltem <- Nfilpd
      if ((fil[ltotfil]==3)|(fil[ltotfil]==4)) {pickfiltem <- pickfiltem-1}
      if (((fil[ltotfil]==3)|(fil[ltotfil]==4))&(pickfil==Nfilpd)) {pos <- ltotfil}
      if (((fil[ltotfil]!=3)&(fil[ltotfil]!=4))|(pickfil!=Nfilpd)) {
                for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&((fil[j]==3)|(fil[j]==4))) {if (pickfiltem==pickfil) {pos <- j}
                                                                                                  pickfiltem <- pickfiltem-1}}
        # Shifts positions to for the subunit to be removed
        for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
                                  filnum[j] <- filnum[j+1]}}
      # Remove subunit and updates parameters
      fil <- fil[-ltotfil]
      filnum <- filnum[-ltotfil]
      Ndepolpd <- Ndepolpd+1
      ltotfil <- ltotfil-1
      NGactD <- NGactD+1
    }
  
  # Eleventh case: Event is an ADF/cofilin non cooperative binding event
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop)) {
    #Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 5
    # Choose a random position for this event to occur
    pos <- ceiling(runif(1,0,Ncofbindnoncoop))
    pos <- filcofbindnoncoop[pos]
    # Place the cofilin at the chosen site on fil
      if (fil[pos]==3) {fil[pos] <- 13}
      if (fil[pos]==4) {fil[pos] <- 14}
    # Remove 1 free cofilin
    Ncof_free <- Ncof_free-1
    # Counting new event
    Nbcofbindnoncoop <- Nbcofbindnoncoop+1
  }
  
  # Twelth case: Event is an ADF/cofilin single cooperative binding event
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 5
    # Choose a random position for this event to occur
    pos <- ceiling(runif(1,0,Ncofbindcoop1))
    pos <- filcofbindcoop1[pos]
    # Place the cofilin at the chosen site on fil
      if (fil[pos]==3) {fil[pos] <- 13}
      if (fil[pos]==4) {fil[pos] <- 14}
    # Remove 1 free cofilin
    Ncof_free <- Ncof_free-1
    # Counting new event
    Nbcofbindcoop1 <- Nbcofbindcoop1+1
  }
  
  # Thirteenth case: Event is an ADF/cofilin double cooperative binding event
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 5
    # Choose a random position for this event to occur
    pos <- ceiling(runif(1,0,Ncofbindcoop2))
    pos <- filcofbindcoop2[pos]
    # Place the cofilin at the chosen site on fil
      if (fil[pos]==3) {fil[pos] <- 13}
      if (fil[pos]==4) {fil[pos] <- 14}
    # Remove 1 free cofilin
    Ncof_free <- Ncof_free-1
    # Counting new event
    Nbcofbindcoop2 <- Nbcofbindcoop2+1
  }
  
  # Fourteenth case: Event is an ADF/cofilin non cooperative unbinding event
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 5
    # Choose a random position for this event to occur
    pos <- ceiling(runif(1,0,Ncofunbindnoncoop))
    pos <- filcofunbindnoncoop[pos]
    # Place the cofilin at the chosen site on fil
      if (fil[pos]==13) {fil[pos] <- 3}
      if (fil[pos]==14) {fil[pos] <- 4}
    # Add 1 free cofilin
    Ncof_free <- Ncof_free+1
    # Counting new event
    Nbcofunbindnoncoop <- Nbcofunbindnoncoop+1
  }
  
  # Fifteenth case: Event is an ADF/cofilin single cooperative unbinding event
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop+rcofunbindcoop1)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 5
    # Choose a random position for this event to occur
    pos <- ceiling(runif(1,0,Ncofunbindcoop1))
    pos <- filcofunbindcoop1[pos]
    # Place the cofilin at the chosen site on fil
      if (fil[pos]==13) {fil[pos] <- 3}
      if (fil[pos]==14) {fil[pos] <- 4}
    # Remove 1 free cofilin
    Ncof_free <- Ncof_free+1
    # Counting new event
    Nbcofunbindcoop1 <- Nbcofunbindcoop1+1
  }
  
  # Sixteenth case: Event is an ADF/cofilin double cooperative unbinding event
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop+rcofunbindcoop1)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop+rcofunbindcoop1+rcofunbindcoop2)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 5
    # Choose a random position for this event to occur
    pos <- ceiling(runif(1,0,Ncofunbindcoop2))
    pos <- filcofunbindcoop2[pos]
    # Place the cofilin at the chosen site on fil
      if (fil[pos]==13) {fil[pos] <- 3}
      if (fil[pos]==14) {fil[pos] <- 4}
    # Remove 1 free cofilin
    Ncof_free <- Ncof_free+1
    # Counting new event
    Nbcofunbindcoop2 <- Nbcofunbindcoop2+1
  }
  
  # Seventeenth case: Event is a cofilin-bound ADP-subunit barbed end depolymerization
  if ((event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop+rcofunbindcoop1+rcofunbindcoop2)&(event<rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop+rcofunbindcoop1+rcofunbindcoop2+rdepolbdcof)) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 3
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilbdcof))
    # Finds where the cofilin-ADP-bound pointed end of this filament is located
    pickfiltem <- 0
    if (((fil[1]==13)|(fil[1]==14))) {pickfiltem <- pickfiltem+1}
    if (((fil[1]==13)|(fil[1]==14))&(pickfil==1)) {pos <- 1}
    if (((fil[1]!=13)&(fil[1]!=14))|(pickfil!=1)) {
      for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&((fil[j]==13)|(fil[j]==14))) {pickfiltem <- pickfiltem+1}
        if (pickfiltem==pickfil) {pos <- j}
        if (pickfiltem==pickfil) break}}
    # Shifts positions to for the subunit to be removed
    if (pos!=ltotfil) {for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
    filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolbdcof <- Ndepolbdcof+1
    ltotfil <- ltotfil-1
    NGactD <- NGactD+1
    # Add 1 free cofilin
    Ncof_free <- Ncof_free+1
  }
  
  # Eighteenth case: Event is a cofilin-bound ADP-subunit pointed end depolymerization
  if (event>=rpolbt+rpolpt+rpolbd+rpolpd+rdepolbt+rdepolbdp+rdepolbd+rdepolpt+rdepolpdp+rdepolpd+rcofbindnoncoop+rcofbindcoop1+rcofbindcoop2+rcofunbindnoncoop+rcofunbindcoop1+rcofunbindcoop2+rdepolbdcof) {
    # Case type (=1 if barbed end polymerization; =2 if pointed end polymerization; =3 if barbed end depolymerization; = 4 if pointed end depolymerization; =5 if cofilin binding or unbinding)
    casetype <- 4
    # Chooses randomly which filament will be depolymerizing
    pickfil <- ceiling(runif(1,0,Nfilpdcof))
    # Finds where the cofilin-ADP-bound pointed end of this filament is located
    pickfiltem <- Nfilpdcof
    if (fil[ltotfil]>=10) {pickfiltem <- pickfiltem-1}
    if ((fil[ltotfil]>=10)&(pickfil==Nfilpdcof)) {pos <- ltotfil}
    if ((fil[ltotfil]<=10)|(pickfil!=Nfilpdcof)) {
      for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]>=10)) {if (pickfiltem==pickfil) {pos <- j}
        pickfiltem <- pickfiltem-1}}
      # Shifts positions to for the subunit to be removed
      for (j in pos:(ltotfil-1)) {fil[j] <- fil[j+1]
      filnum[j] <- filnum[j+1]}}
    # Remove subunit and updates parameters
    fil <- fil[-ltotfil]
    filnum <- filnum[-ltotfil]
    Ndepolpdcof <- Ndepolpdcof+1
    ltotfil <- ltotfil-1
    NGactD <- NGactD+1
    # Add 1 free cofilin
    Ncof_free <- Ncof_free+1
  }

  # Update position vectors
  # Case of a barbed end polymerization event
  if (casetype==1){
      for (j in (ltotfil:pos)) {
        # Shift positions to account for the new subunit integrated
        filcofbindnoncoop[filcofbindnoncoop==j] <- j+1
        filcofbindcoop1[filcofbindcoop1==j] <- j+1
        filcofbindcoop2[filcofbindcoop2==j] <- j+1
        filcofunbindnoncoop[filcofunbindnoncoop==j] <- j+1
        filcofunbindcoop1[filcofunbindcoop1==j] <- j+1
        filcofunbindcoop2[filcofunbindcoop2==j] <- j+1
      }
      if ((fil[pos+1]<=10)&((fil[pos]==3)|(fil[pos]==4))) {filcofbindnoncoop<-c(filcofbindnoncoop,pos)}
      if ((fil[pos+1]>=10)&((fil[pos]==3)|(fil[pos]==4))) {filcofbindcoop1<-c(filcofbindcoop1,pos)}
  }
  
  # Case of a pointed end polymerization event
  if (casetype==2){
    for (j in (ltotfil:(pos+1))) {
        # Shift positions to account for the new subunit integrated
        filcofbindnoncoop[filcofbindnoncoop==j] <- j+1
        filcofbindcoop1[filcofbindcoop1==j] <- j+1
        filcofbindcoop2[filcofbindcoop2==j] <- j+1
        filcofunbindnoncoop[filcofunbindnoncoop==j] <- j+1
        filcofunbindcoop1[filcofunbindcoop1==j] <- j+1
        filcofunbindcoop2[filcofunbindcoop2==j] <- j+1
    }
    if ((fil[pos]<=10)&((fil[pos+1]==3)|(fil[pos+1]==4))) {filcofbindnoncoop<-c(filcofbindnoncoop,(pos+1))}
    if ((fil[pos]>=10)&((fil[pos+1]==3)|(fil[pos+1]==4))) {filcofbindcoop1<-c(filcofbindcoop1,(pos+1))}
  }
    
  # Case of a barbed end depolymerization event
  if (casetype==3){
    filcofbindnoncoop <- filcofbindnoncoop[filcofbindnoncoop!=pos]
    filcofbindcoop1 <- filcofbindcoop1[filcofbindcoop1!=pos]
    filcofunbindnoncoop <- filcofunbindnoncoop[filcofunbindnoncoop!=pos]
    filcofunbindcoop1 <- filcofunbindcoop1[filcofunbindcoop1!=pos]
    filcofbindnoncoop <- filcofbindnoncoop[filcofbindnoncoop!=(pos+1)]
    filcofbindcoop1 <- filcofbindcoop1[filcofbindcoop1!=(pos+1)]
    filcofbindcoop2 <- filcofbindcoop2[filcofbindcoop2!=(pos+1)]
    filcofunbindnoncoop <- filcofunbindnoncoop[filcofunbindnoncoop!=(pos+1)]
    filcofunbindcoop1 <- filcofunbindcoop1[filcofunbindcoop1!=(pos+1)]
    filcofunbindcoop2 <- filcofunbindcoop2[filcofunbindcoop2!=(pos+1)]
    for (j in ((pos+2):(ltotfil+1))) {
      # Shift positions to account for the new subunit removed
      filcofbindnoncoop[filcofbindnoncoop==j] <- j-1
      filcofbindcoop1[filcofbindcoop1==j] <- j-1
      filcofbindcoop2[filcofbindcoop2==j] <- j-1
      filcofunbindnoncoop[filcofunbindnoncoop==j] <- j-1
      filcofunbindcoop1[filcofunbindcoop1==j] <- j-1
      filcofunbindcoop2[filcofunbindcoop2==j] <- j-1
    }
    if (pos<=ltotfil) {
      if ((pos+1)<=ltotfil) {if ((fil[pos]<=10)&(fil[pos]>=3)&(fil[pos+1]<=10)) {filcofbindnoncoop<-c(filcofbindnoncoop,pos)}}
      if ((pos+1)<=ltotfil) {if ((fil[pos]<=10)&(fil[pos]>=3)&(fil[pos+1]>=10)) {filcofbindcoop1<-c(filcofbindcoop1,pos)}}
      if ((pos+1)<=ltotfil) {if ((fil[pos]>=10)&(fil[pos+1]<=10)) {filcofunbindnoncoop<-c(filcofunbindnoncoop,pos)}}
      if ((pos+1)<=ltotfil) {if ((fil[pos]>=10)&(fil[pos+1]>=10)) {filcofunbindcoop1<-c(filcofunbindcoop1,pos)}}
      if ((pos+1)>ltotfil) {if ((fil[pos]<=10)&(fil[pos]>=3)) {filcofbindnoncoop<-c(filcofbindnoncoop,pos)}}
      if ((pos+1)>ltotfil) {if (fil[pos]>=10) {filcofunbindnoncoop<-c(filcofunbindnoncoop,pos)}}
    }}
  
  # Case of a pointed end depolymerization event
  if (casetype==4){
    filcofbindnoncoop <- filcofbindnoncoop[filcofbindnoncoop!=pos]
    filcofbindcoop1 <- filcofbindcoop1[filcofbindcoop1!=pos]
    filcofunbindnoncoop <- filcofunbindnoncoop[filcofunbindnoncoop!=pos]
    filcofunbindcoop1 <- filcofunbindcoop1[filcofunbindcoop1!=pos]
    filcofbindnoncoop <- filcofbindnoncoop[filcofbindnoncoop!=(pos-1)]
    filcofbindcoop1 <- filcofbindcoop1[filcofbindcoop1!=(pos-1)]
    filcofbindcoop2 <- filcofbindcoop2[filcofbindcoop2!=(pos-1)]
    filcofunbindnoncoop <- filcofunbindnoncoop[filcofunbindnoncoop!=(pos-1)]
    filcofunbindcoop1 <- filcofunbindcoop1[filcofunbindcoop1!=(pos-1)]
    filcofunbindcoop2 <- filcofunbindcoop2[filcofunbindcoop2!=(pos-1)]
    for (j in ((pos+1):(ltotfil+1))) {
      # Shift positions to account for the new subunit removed
      filcofbindnoncoop[filcofbindnoncoop==j] <- j-1
      filcofbindcoop1[filcofbindcoop1==j] <- j-1
      filcofbindcoop2[filcofbindcoop2==j] <- j-1
      filcofunbindnoncoop[filcofunbindnoncoop==j] <- j-1
      filcofunbindcoop1[filcofunbindcoop1==j] <- j-1
      filcofunbindcoop2[filcofunbindcoop2==j] <- j-1
    }
    if ((pos-1)>0) {
      if ((pos-2)<=0) {if ((fil[pos-1]<=10)&(fil[pos-1]>=3)) {filcofbindnoncoop<-c(filcofbindnoncoop,(pos-1))}}
      if ((pos-2)>0) {if ((fil[pos-2]<=10)&(fil[pos-1]<=10)&(fil[pos-1]>=3)) {filcofbindnoncoop<-c(filcofbindnoncoop,(pos-1))}}
      if ((pos-2)>0) {if ((fil[pos-2]>=10)&(fil[pos-1]<=10)&(fil[pos-1]>=3)) {filcofbindcoop1<-c(filcofbindcoop1,(pos-1))}}
      if ((pos-2)<=0) {if (fil[pos-1]>=10) {filcofunbindnoncoop<-c(filcofunbindnoncoop,(pos-1))}}
      if ((pos-2)>0) {if ((fil[pos-2]>=10)&(fil[pos-1]>=10)) {filcofunbindcoop1<-c(filcofunbindcoop1,(pos-1))}}
      if ((pos-2)>0) {if ((fil[pos-2]<=10)&(fil[pos-1]>=10)) {filcofunbindnoncoop<-c(filcofunbindnoncoop,(pos-1))}}
    }}
  
  # Case of a cofilin binding/unbinding event
  if (casetype==5){
      # 1/ Erase previous attributions in each position vectors for the sites of concern
      for (j in ((pos-1):(pos+1))) {
        if ((j>=1)&(j<=ltotfil)) {
          filcofbindnoncoop <- filcofbindnoncoop[filcofbindnoncoop!=j]
          filcofbindcoop1 <- filcofbindcoop1[filcofbindcoop1!=j]
          filcofbindcoop2 <- filcofbindcoop2[filcofbindcoop2!=j]
          filcofunbindnoncoop <- filcofunbindnoncoop[filcofunbindnoncoop!=j]
          filcofunbindcoop1 <- filcofunbindcoop1[filcofunbindcoop1!=j]
          filcofunbindcoop2 <- filcofunbindcoop2[filcofunbindcoop2!=j]
          
          # 2/ Recalculate new attributions for the sites of concern
          # Are neighboring sites occupied AND on the filament? If yes, prevsite or nextsite turn to 1
          # Are neighboring sites not occupied OR on a different filament? If yes, prevsite remains 0
          prevsite <- 0
          if (((j-1)>=1)&&(filnum[j-1]==filnum[j])&&(fil[j-1]>10)) {prevsite <- 1}
          nextsite <- 0
          if (((j+1)<=ltotfil)&&(filnum[j+1]==filnum[j])&&(fil[j+1]>10)) {nextsite <- 1}
          
          # Updating position vectors
          # Conditions for binding
          if ((fil[j]<10)&(fil[j]>2)) {if ((prevsite==0)&(nextsite==0)) {filcofbindnoncoop<-c(filcofbindnoncoop,j)}
                                      if (((prevsite==0)&(nextsite==1))|((prevsite==1)&(nextsite==0))) {filcofbindcoop1<-c(filcofbindcoop1,j)}
                                      if ((prevsite==1)&(nextsite==1)) {filcofbindcoop2<-c(filcofbindcoop2,j)}}
          # Conditions for unbinding
          if (fil[j]>10) {if ((prevsite==0)&(nextsite==0)) {filcofunbindnoncoop<-c(filcofunbindnoncoop,j)}
                          if (((prevsite==0)&(nextsite==1))|((prevsite==1)&(nextsite==0))) {filcofunbindcoop1<-c(filcofunbindcoop1,j)}
                          if ((prevsite==1)&(nextsite==1)) {filcofunbindcoop2<-c(filcofunbindcoop2,j)}}
      }}}
      
  # Get a random number between 0 and 1 and update the time to t+dt
  u<-runif(1,0,1)
  dt<-(-log(u)/r0)
  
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
                                                 Nphosr <- Nphosr+1
                                                 # Need to update position vectors after phosphate release
                                                 # 1/ Erase previous attributions in each position vectors for the sites of concern
                                                 for (k in ((j-1):(j+1))) {
                                                   if ((k>=1)&(k<=ltotfil)) {
                                                     filcofbindnoncoop <- filcofbindnoncoop[filcofbindnoncoop!=k]
                                                     filcofbindcoop1 <- filcofbindcoop1[filcofbindcoop1!=k]
                                                     filcofbindcoop2 <- filcofbindcoop2[filcofbindcoop2!=k]
                                                     filcofunbindnoncoop <- filcofunbindnoncoop[filcofunbindnoncoop!=k]
                                                     filcofunbindcoop1 <- filcofunbindcoop1[filcofunbindcoop1!=k]
                                                     filcofunbindcoop2 <- filcofunbindcoop2[filcofunbindcoop2!=k]
                                                     
                                                     # 2/ Recalculate new attributions for the sites of concern
                                                     # Are neighboring sites occupied AND on the filament? If yes, prevsite or nextsite turn to 1
                                                     # Are neighboring sites not occupied OR on a different filament? If yes, prevsite remains 0
                                                     prevsite <- 0
                                                     if (((k-1)>=1)&&(filnum[k-1]==filnum[k])&&(fil[k-1]>10)) {prevsite <- 1}
                                                     nextsite <- 0
                                                     if (((k+1)<=ltotfil)&&(filnum[k+1]==filnum[k])&&(fil[k+1]>10)) {nextsite <- 1}
                                                     
                                                     # Updating position vectors
                                                     # Conditions for binding
                                                    if ((fil[k]<10)&(fil[k]>2)) {if ((prevsite==0)&(nextsite==0)) {filcofbindnoncoop<-c(filcofbindnoncoop,k)}
                                                                                 if (((prevsite==0)&(nextsite==1))|((prevsite==1)&(nextsite==0))) {filcofbindcoop1<-c(filcofbindcoop1,k)}
                                                                                 if ((prevsite==1)&(nextsite==1)) {filcofbindcoop2<-c(filcofbindcoop2,k)}}
                                                     # Conditions for unbinding
                                                    if (fil[k]>10) {if ((prevsite==0)&(nextsite==0)) {filcofunbindnoncoop<-c(filcofunbindnoncoop,k)}
                                                                                                     if (((prevsite==0)&(nextsite==1))|((prevsite==1)&(nextsite==0))) {filcofunbindcoop1<-c(filcofunbindcoop1,k)}
                                                                                                     if ((prevsite==1)&(nextsite==1)) {filcofunbindcoop2<-c(filcofunbindcoop2,k)}}
                                                   }}}}}
  
  
  # Proceed to random severing of the filaments at cofilin/bare interfaces
  # tau5 is the characteristic time of severing
  tau5 <- 1/ksever
  # probasever is the probability that a severing even occurs at a cofilin/bare interface
  probasever <- 1-exp(-(dt/tau5))
  for (j in (ltotfil-1):1) {if ((((fil[j]>10)&(fil[j+1]<10))|((fil[j]<10)&(fil[j+1]>10)))&(filnum[j]==filnum[j+1])) {
                                            urelease <- runif(1,0,1)
                                            if (urelease < probasever) {
                                                        #update filnum if severing occurs
                                                        for (k in 1:(ltotfil-j)) {filnum[j+k] <- filnum[j+k]+1}
                                                        Nsever <- Nsever + 1
                                                        # Need to update position vectors after severing (seuls filcofbindcoop1 et filcofbindcoop2 sont concernés)
                                                        # 1/ Erase previous attributions in each position vectors for the sites of concern
                                                        for (k in (j:(j+1))) {
                                                        if ((k>=1)&(k<=ltotfil))  {
                                                        filcofbindcoop1 <- filcofbindcoop1[filcofbindcoop1!=k]
                                                        filcofbindcoop2 <- filcofbindcoop2[filcofbindcoop2!=k]
                                                                              
                                                        # 2/ Recalculate new attributions for the sites of concern
                                                        # Are neighboring sites occupied AND on the filament? If yes, prevsite or nextsite turn to 1
                                                        # Are neighboring sites not occupied OR on a different filament? If yes, prevsite remains 0
                                                        prevsite <- 0
                                                        if (((k-1)>=1)&&(filnum[k-1]==filnum[k])&&(fil[k-1]>10)) {prevsite <- 1}
                                                        nextsite <- 0
                                                        if (((k+1)<=ltotfil)&&(filnum[k+1]==filnum[k])&&(fil[k+1]>10)) {nextsite <- 1}
                                                                              
                                                        # Updating position vectors
                                                        if ((fil[k]<10)&(fil[k]>2)) {if ((prevsite==0)&(nextsite==0)) {filcofbindnoncoop<-c(filcofbindnoncoop,k)}
                                                        if (((prevsite==0)&(nextsite==1))|((prevsite==1)&(nextsite==0))) {filcofbindcoop1<-c(filcofbindcoop1,k)}}
                                                        }}}}}
          
  
  # Update the number of sites of each type
  Ncofbindnoncoop <- length(filcofbindnoncoop)
  Ncofbindcoop1 <- length(filcofbindcoop1)
  Ncofbindcoop2 <- length(filcofbindcoop2)
  Ncofunbindnoncoop <- length(filcofunbindnoncoop)
  Ncofunbindcoop1 <- length(filcofunbindcoop1)
  Ncofunbindcoop2 <- length(filcofunbindcoop2)}
  
  # Time is incremented here
  t<-t+dt
  
  # Total number of ADP* which have left the filament from the beginning of the experiment
  NADPsfil <- 0
  for (m in 1:ltotfil) {if ((fil[m]==3)|(fil[m]==13)) {NADPsfil <- NADPsfil+1}}
  # Number of ADP* still bound to G-actin
  NGactD3 <- ltotfilinit-NADPsfil-Nbreleased_ADP3
  
  # Calculate the concentration of actin and ADF/cofilin not bound to filaments
  if (Ncoftot!=0) {cofconc_free <- coftotconc*Ncof_free/Ncoftot} else {cofconc_free <- 0}
  GactT <- acttotconc*NGactT/Nacttot
  GactD <- acttotconc*NGactD/Nacttot
  # Specific to pre-bound ADP
  GactD3 <- acttotconc*NGactD3/Nacttot
  
  # Calculate concentration of G-ADP actin monomers free or bound to ADF/cofilin
  GactD_bound <- 0.5*((cofconc_free+GactD+KdcofGd)-sqrt((cofconc_free+GactD+KdcofGd)^2-4*GactD*cofconc_free))
  GactD3_bound <- 0.5*((cofconc_free+GactD3+KdcofGd)-sqrt((cofconc_free+GactD3+KdcofGd)^2-4*GactD3*cofconc_free))
  GactD_free <- GactD-GactD_bound
  GactD3_free <- GactD3-GactD3_bound
  # Deduce the number of molecules of G-ADP actin monomers free or bound to ADF/cofilin
  if ((GactD_bound+GactD_free)!=0) {NGactD_free <- round((GactD_free/(GactD_bound+GactD_free))*NGactD)} else {NGactD_free <- 0}
  NGactD_bound <- NGactD-NGactD_free
  if ((GactD3_bound+GactD3_free)!=0) {NGactD3_free <- round((GactD3_free/(GactD3_bound+GactD3_free))*NGactD3)} else {NGactD3_free <- 0}
  NGactD3_bound <- NGactD3-NGactD3_free
  
  # Proceed to random nucleotide exchange on free ADP-actin monomers
  # tau3 is the characteristic time of nucleotide exchange
  tau3 <- 1/kGex
  # probaGex is the probability that an actin monomer bound to ADP exchange for ATP during dt
  probaGex_free <- 1-exp(-(dt/tau3))
  # A binomial law tells the probability that NGactD exchange a nucleotide within dt
  # Calcul de la probabilité qu'une boule ait un événement. We sample through a binomial law
  resbinomial <- rbinom(1, NGactD_free, probaGex_free)
  resbinomial3_free <- rbinom(1, NGactD3_free, probaGex_free)
  NGactD_free <- NGactD_free-resbinomial
  NGactT <- NGactT+resbinomial
  
  # Proceed to random nucleotide exchange on cofilin-bound ADP-actin monomers
  # tau4 is the characteristic time of nucleotide exchange
  tau4 <- 1/kGexcof
  # probaGex is the probability that an actin monomer bound to ADP exchange for ATP during dt
  probaGex_bound <- 1-exp(-(dt/tau4))
  # A binomial law tells the probability that NGactD exchange a nucleotide within dt
  # Calcul de la probabilité qu'une boule ait un événement. We sample through a binomial law
  resbinomial <- rbinom(1, NGactD_bound, probaGex_bound)
  resbinomial3_bound <- rbinom(1, NGactD3_bound, probaGex_bound)
  NGactD_bound <- NGactD_bound-resbinomial
  NGactT <- NGactT+resbinomial
  
  # Total number of pre-bound ADP released from monomer in solution
  Nbreleased_ADP3 <- Nbreleased_ADP3+resbinomial3_free+resbinomial3_bound
  # Total number of pre-bound ADP which have gone from F- to released in solution
  NADPsfil_tot <- ltotfilinit-Nbreleased_ADP3
  
  # Calculate new concentrations of actin monomers and cofilin
  NGactD <- NGactD_bound+NGactD_free
  if (Ncoftot!=0) {cofconc_free <- coftotconc*Ncof_free/Ncoftot} else {cofconc_free <- 0}
  GactT <- acttotconc*NGactT/Nacttot
  GactD <- acttotconc*NGactD/Nacttot
  
  # Checks new configuration
  Nfilbefore <- Nfil # Number of filaments in the previous configuration
  Nfilbt <- 0
  Nfilbdp <- 0
  Nfilbd <- 0 
  Nfilpt <- 0
  Nfilpdp <- 0
  Nfilpd <- 0
  Nfilbdcof <- 0
  Nfilpdcof <- 0
  if (fil[1]==1) {Nfilbt <- 1}
  if (fil[1]==2) {Nfilbdp <- 1}
  if ((fil[1]>=3)&(fil[1]<=4)) {Nfilbd <- 1}
  if ((fil[1]>=10)) {Nfilbdcof <- 1}
  for (j in 2:ltotfil) {if ((filnum[j-1]!=filnum[j])&(fil[j]==1)) {Nfilbt <- Nfilbt+1}
                        if ((filnum[j-1]!=filnum[j])&(fil[j]==2)) {Nfilbdp <- Nfilbdp+1}
                        if ((filnum[j-1]!=filnum[j])&(fil[j]>=3)&(fil[j]<=4)) {Nfilbd <- Nfilbd+1}
                        if ((filnum[j-1]!=filnum[j])&(fil[j]>=13)) {Nfilbdcof <- Nfilbdcof+1}}
  if (fil[ltotfil]==1) {Nfilpt <- 1}
  if (fil[ltotfil]==2) {Nfilpdp <- 1}
  if ((fil[ltotfil]>=3)&(fil[ltotfil]<=4)) {Nfilpd <- 1}
  if ((fil[ltotfil]>=10)) {Nfilpdcof <- 1}
  for (j in (ltotfil-1):1) {if ((filnum[j]!=filnum[j+1])&(fil[j]==1)) {Nfilpt <- Nfilpt+1}
                            if ((filnum[j]!=filnum[j+1])&(fil[j]==2)) {Nfilpdp <- Nfilpdp+1}
                            if ((filnum[j]!=filnum[j+1])&(fil[j]>=3)&(fil[j]<=4)) {Nfilpd <- Nfilpd+1}
                            if ((filnum[j]!=filnum[j+1])&(fil[j]>=13)) {Nfilpdcof <- Nfilpdcof+1}}
  Nfil <- Nfilbt + Nfilbdp + Nfilbd + Nfilbdcof
  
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
    print(NADPsfil_tot)
    exportres <- c(t,NADPsfil_tot)
    resultsfinal <- rbind(resultsfinal,exportres)}
  
  # Conditions to stop the loop if ADP* is fully released in solution
  if(((floor((i-1)/100)==(i-1)/100))&(NADPsfil_tot==0)) {break}
  if((NADPsfil_tot<10)|(t>40000)){break}
}

 plot(resultsfinal[,1],resultsfinal[,2])

# Runtime evaluation
end.time <- Sys.time()
time.taken <- end.time - start.time
print(time.taken)