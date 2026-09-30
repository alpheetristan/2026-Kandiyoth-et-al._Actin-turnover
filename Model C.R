# Objective of model C:
# This model computes the binding of a single protein based on its affinity (association + dissociation rate constants), binding stoichiometry and cooperativity
# It does not take into account any indirect cooperativity between strands

# Starts clock to evaluate runtime
start.time <- Sys.time()

# INITIAL PARAMETERS TO MODIFY
Ncofinit <- 6280 # Initial number of cofilins (start with 10000)
Nact <- 6280 # Total number of actin sites where cofilin can bind
Nfil <- 1 # Number of filaments (start with 500)
lprot <- 1 # Binding stoichiometry to actin (1 for ADF/cofilin)
actconcinit <- 0.00001 # Initial actin concentration (M)
# Biochemical constants
kcofbind <- 63000 # M-1.s-1
kcofunbind <- 0.44 # s-1
kcofcoop <- 10

# Deduced parameters from the previous ones
conccofinit <- actconcinit*Ncofinit/Nact # Deduced cofilin concentration (M)
Nactperfil <- Nact/Nfil # Number of sites per filament
Ncoffree <- Ncofinit # Number of free cofilins (= Nact at time 0)
Na <- 6.023*10^23 # Avogadro constant
V <- Ncofinit/conccofinit/Na

# Error message if lprot is longer than Nactperfil
if (lprot>Nactperfil) {stop("Warning: Filaments too short for protein binding")}

# Filaments initialization
# fil is a single vector representing all the filaments placed one after the others.
fil <- NULL
for (i in 1:Nact) {fil[i] <- 0}
#filclus is a single vector recording clusters appearance time
filclus <- NULL
for (i in 1:Nact) {filclus[i] <- 0}

# Number of sites of each type
Nactbindnoncoop <- (Nactperfil-lprot+1)*Nfil # Number of sites available for non cooperative binding
Nactbindcoop1 <- 0 # Number of sites available for single cooperative binding (= 0 at the beginning)
Nactbindcoop2 <- 0 # Number of sites available for double cooperative binding (= 0 at the beginning)
Nactunbindnoncoop <- 0 # Number of sites available for non cooperative unbinding (= 0 at the beginning)
Nactunbindcoop1 <- 0 # Number of sites available for single cooperative unbinding (= 0 at the beginning)
Nactunbindcoop2 <- 0 # Number of sites available for double cooperative unbinding (= 0 at the beginning)

# Counting of the different types of events
Nbbindnoncoop <- 0 # Non cooperative binding event
Nbbindcoop1 <- 0 # Single cooperative binding event
Nbbindcoop2 <- 0 # Double cooperative binding event
Nbunbindnoncoop <- 0 # Non cooperative unbinding event
Nbunbindcoop1 <- 0 # Single cooperative unbinding event
Nbunbindcoop2 <- 0 # Double cooperative unbinding event

Nsever <- 0

# The following vectors record positions
# filbindnoncoop is a vector recording the Nactbindnoncoop positions available along fil for non cooperative binding
# (at time zero, some values are removed so that cofilin can't overlap between two filaments)
filbindnoncoop<-NULL
for (i in 1:Nact) {quelfil<-ceiling(i/Nactperfil)
                  quelpos<-i-(Nactperfil*(quelfil-1))
                  if (quelpos<=(Nactperfil-lprot+1)) {filbindnoncoop[i]<-i
                                                      } else {filbindnoncoop[i]<-0}
                  }
filbindnoncoop <- filbindnoncoop[filbindnoncoop!=0]
# filbindcoop1 is a vector recording the positions available along fil for single cooperative binding
filbindcoop1<-NULL
# filbindcoop2 is a vector recording the positions available along fil for single cooperative binding
filbindcoop2<-NULL
# filunbindnoncoop is a vector recording the positions available along fil for non cooperative unbinding
filunbindnoncoop<-NULL
# filunbindcoop1 is a vector recording the positions available along fil for single cooperative unbinding
filunbindcoop1<-NULL
# filunbindcoop2 is a vector recording the positions available along fil for double cooperative unbinding
filunbindcoop2<-NULL

# Number of rounds for the simulation (upgrade later so that simulation stops at steady state)
nbsimu <- 300000000
resultsfinal <- NULL

# Clock
t <- 0

# MAIN LOOP
for (i in 1:nbsimu) {
        # Calculate the new transition rates
        rbindnoncoop <- kcofbind/Na/V*Nactbindnoncoop*Ncoffree
        rbindcoop1 <- kcofbind/Na/V*kcofcoop*Nactbindcoop1*Ncoffree
        rbindcoop2 <- kcofbind/Na/V*kcofcoop*kcofcoop*Nactbindcoop2*Ncoffree
        runbindnoncoop <- kcofunbind*Nactunbindnoncoop
        runbindcoop1 <- kcofunbind/kcofcoop*Nactunbindcoop1
        runbindcoop2 <- kcofunbind/kcofcoop/kcofcoop*Nactunbindcoop2
        
        # Calculate the sum of the transition rates          
        r0<-rbindnoncoop+rbindcoop1+rbindcoop2+runbindnoncoop+runbindcoop1+runbindcoop2
        
        # Pick a random number to choose among the possible events: 
        event<-runif(1,0,r0)
        
        # First case: Event is a non cooperative binding
        if (event<rbindnoncoop) {
                
                # Choose a random position for this event to occur
                pos <- ceiling(runif(1,0,Nactbindnoncoop))
                pos <- filbindnoncoop[pos]
                
                # Place the cofilin at the chosen site on fil and update filclus
                for (j in 1:lprot) {fil[pos+j-1]<-j
                                    filclus[pos+j-1]<-t}
                
                # Remove 1 free cofilin
                Ncoffree <- Ncoffree-1
                
                # Counting new event
                Nbbindnoncoop <- Nbbindnoncoop+1
                }
        
        # Second case: Event is a single cooperative binding
        if ((event>=rbindnoncoop)&(event<rbindnoncoop+rbindcoop1)) {
                
                # Choose a random position for this event to occur
                pos <- ceiling(runif(1,0,Nactbindcoop1))
                pos <- filbindcoop1[pos]
                
                # Place the cofilin at the chosen site on fil and update filclus
                for (j in 1:lprot) {fil[pos+j-1]<-j}

                if (((pos-1)>=1)&&((ceiling((pos-1)/Nactperfil))==(ceiling((pos)/Nactperfil)))&&(fil[pos-1]!=0)) {for (j in 1:lprot) {filclus[pos+j-1]<-filclus[pos-1]}}
                if (((pos+lprot)<=Nact)&&((ceiling((pos+lprot)/Nactperfil))==(ceiling((pos+lprot-1)/Nactperfil)))&&(fil[pos+lprot]!=0)) {for (j in 1:lprot) {filclus[pos+j-1]<-filclus[pos+lprot]}}
                
                # Remove 1 free cofilin
                Ncoffree <- Ncoffree-1
                
                # Counting new event
                Nbbindcoop1 <- Nbbindcoop1+1
        }       
                
        # Third case: Event is a double cooperative binding
        if ((event>=rbindnoncoop+rbindcoop1)&(event<rbindnoncoop+rbindcoop1+rbindcoop2)) {
                # Choose a random position for this event to occur
                pos <- ceiling(runif(1,0,Nactbindcoop2))
                pos <- filbindcoop2[pos]
                
                # Place the cofilin at the chosen site on fil and update filclus
                for (j in 1:lprot) {fil[pos+j-1]<-j
                                    filclus[pos+j-1]<-min(filclus[pos-1],filclus[pos+lprot])}
                
                # Remove 1 free cofilin
                Ncoffree <- Ncoffree-1
                
                # Counting new event
                Nbbindcoop2 <- Nbbindcoop2+1
        }
        
        # Forth case: Event is a non cooperative unbinding
        if ((event>=rbindnoncoop+rbindcoop1+rbindcoop2)&(event<rbindnoncoop+rbindcoop1+rbindcoop2+runbindnoncoop)) {
                # Choose a random position for this event to occur
                pos <- ceiling(runif(1,0,Nactunbindnoncoop))
                pos <- filunbindnoncoop[pos]
                
                # Remove cofilin at the chosen site on fil and update filclus
                for (j in 1:lprot) {fil[pos+j-1]<-0}
                
                # update filclus
                for (j in 1:lprot) {filclus[pos+j-1]<-0}
                
                # Add 1 free cofilin
                Ncoffree <- Ncoffree+1
                
                # Counting new event
                Nbunbindnoncoop <- Nbunbindnoncoop+1
        }
        
        # Fifth case: Event is a single cooperative unbinding
        if ((event>=rbindnoncoop+rbindcoop1+rbindcoop2+runbindnoncoop)&(event<rbindnoncoop+rbindcoop1+rbindcoop2+runbindnoncoop+runbindcoop1)) {
                # Choose a random position for this event to occur
                pos <- ceiling(runif(1,0,Nactunbindcoop1))
                pos <- filunbindcoop1[pos]
                
                # Remove cofilin at the chosen site on fil and update filclus
                for (j in 1:lprot) {fil[pos+j-1]<-0
                                    filclus[pos+j-1]<-0}
                
                # Add 1 free cofilin
                Ncoffree <- Ncoffree+1
                
                # Counting new event
                Nbunbindcoop1 <- Nbunbindcoop1+1
        }
        
        # Sixth case: Event is a double cooperative unbinding
        if ((event>=rbindnoncoop+rbindcoop1+rbindcoop2+runbindnoncoop+runbindcoop1)&(event<rbindnoncoop+rbindcoop1+rbindcoop2+runbindnoncoop+runbindcoop1+runbindcoop2)) {
                # Choose a random position for this event to occur
                pos <- ceiling(runif(1,0,Nactunbindcoop2))
                pos <- filunbindcoop2[pos]
                
                # Remove cofilin at the chosen site on fil and update filclus
                for (j in 1:lprot) {fil[pos+j-1]<-0
                                    filclus[pos+j-1]<-0}
                
                # Add 1 free cofilin
                Ncoffree <- Ncoffree+1
                
                # Counting new event
                Nbunbindcoop2 <- Nbunbindcoop2+1
        }
        
        # Update position vectors
        # Calculate vector Numfil which assigns a filament number to each position to be recalculated
        Numfil <- NULL
        for (j in ((pos-lprot-1):(pos+2*lprot))) {
                if ((j>=1)&(j<=Nact)) {
                        Numfil[j] <- ceiling(j/Nactperfil)
                }}
        
        # 1/ Erase previous attributions in each position vectors for the sites of concern
        for (j in ((pos-lprot):(pos+lprot))) {
          
                if ((j>=1)&(j<=Nact)) {
                        filbindnoncoop <- filbindnoncoop[filbindnoncoop!=j]
                        filbindcoop1 <- filbindcoop1[filbindcoop1!=j]
                        filbindcoop2 <- filbindcoop2[filbindcoop2!=j]
                        filunbindnoncoop <- filunbindnoncoop[filunbindnoncoop!=j]
                        filunbindcoop1 <- filunbindcoop1[filunbindcoop1!=j]
                        filunbindcoop2 <- filunbindcoop2[filunbindcoop2!=j]
            
        # 2/ Recalculate new attributions for the sites of concern
        # Are sites all empty? If yes, sitetest remains equal to 0
        # Are sites all on the same filament? If yes, filtest remains equal to 0
                        sitetest <- 0
                        filtest <- 0
                        for (k in 0:(lprot-1)) {if ((j+k)<=Nact) {sitetest <- sitetest+fil[j+k]
                                                                  if (Numfil[j]!=Numfil[j+k]) {filtest <- 1}
                                                                                              } else {sitetest <- 1}}
                        
        # Are neighboring sites occupied AND on the filament? If yes, prevsite or nextsite turn to 1
        # Are neighboring sites not occupied OR on a different filament? If yes, prevsite remains 0
                        prevsite <- 0
                        if (((j-1)>=1)&&(Numfil[j-1]==Numfil[j])&&(fil[j-1]!=0)) {prevsite <- 1}
                        nextsite <- 0
                        if (((j+lprot)<=Nact)&&(Numfil[j+lprot]==Numfil[j+lprot-1])&&(fil[j+lprot]!=0)) {nextsite <- 1}
                        
        # Updating position vectors
        # Conditions for binding
                        if ((sitetest==0)&(filtest==0)) {if ((prevsite==0)&(nextsite==0)) {filbindnoncoop<-c(filbindnoncoop,j)}
                                                        if (((prevsite==0)&(nextsite==1))|((prevsite==1)&(nextsite==0))) {filbindcoop1<-c(filbindcoop1,j)}
                                                        if ((prevsite==1)&(nextsite==1)) {filbindcoop2<-c(filbindcoop2,j)}}
        # Conditions for unbinding
                        if ((fil[j]==1)&(filtest==0)) {if ((prevsite==0)&(nextsite==0)) {filunbindnoncoop<-c(filunbindnoncoop,j)}
                                                      if (((prevsite==0)&(nextsite==1))|((prevsite==1)&(nextsite==0))) {filunbindcoop1<-c(filunbindcoop1,j)}
                                                      if ((prevsite==1)&(nextsite==1)) {filunbindcoop2<-c(filunbindcoop2,j)}}
          }
        }
        
        # Update the number of sites of each type
        Nactbindnoncoop <- length(filbindnoncoop)
        Nactbindcoop1 <- length(filbindcoop1)
        Nactbindcoop2 <- length(filbindcoop2)
        Nactunbindnoncoop <- length(filunbindnoncoop)
        Nactunbindcoop1 <- length(filunbindcoop1)
        Nactunbindcoop2 <- length(filunbindcoop2)

        
        # Get a random number between 0 and 1 and update the time to t+dt
        u<-runif(1,0,1)
        dt<-(-log(u)/r0)
        t<-t+dt
        

#### Calculating interesting output parameters
        ## Number of interfaces
        Ninter <- Nactbindcoop1+2*Nactbindcoop2
        ## Occupancy
        Nactfree <- sum(fil==0)
        occupancy <- (Nact-Nactfree)*100/Nact
        ## Domain size
        # Initialize domain size variables
        num_domains <- 0
        current_domain_size <- 0
        domain_sizes <- c()
        # Loop through the vector
        for (i in 1:length(fil)) {
              if (fil[i] == 1) {
                       current_domain_size <- current_domain_size + 1
                       } else {
                       if (current_domain_size > 0) {
                                     num_domains <- num_domains + 1
                                     domain_sizes <- c(domain_sizes, current_domain_size)
                                     current_domain_size <- 0
                                            }
                                          }
                                        }
         # Check if the vector ends with a domain of 1s
         if (current_domain_size > 0) {
                      num_domains <- num_domains + 1
                      domain_sizes <- c(domain_sizes, current_domain_size)
                      }
        ## Number of domains of size >23
        ncluster23 <- sum(domain_sizes>=23)
        ## Calculate average domain size
        average_size <- if (num_domains > 0) mean(domain_sizes) else 0
        temtemx <- rbindcoop1-runbindcoop1
        
        ## Export variables
        exportres <- c(t,Nactfree,Ncoffree,occupancy,num_domains,average_size,Nsever,ncluster23)
        resultsfinal <- rbind(resultsfinal,exportres)

}

plot(resultsfinal[,1],resultsfinal[,4])
plot(resultsfinal[,1],resultsfinal[,6])
plot(resultsfinal[,1],resultsfinal[,8])
write.csv(resultsfinal, "~//Desktop//repos//mydata.csv", row.names=FALSE)

# Runtime evaluation
end.time <- Sys.time()
time.taken <- end.time - start.time
print(time.taken)