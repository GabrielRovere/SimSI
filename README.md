# SimSI
Simulation of social interaction for aquaculture breeding programs.

# Objective
Code in R to run simulations similar to the ones reported in the manuscript reference number HDY-26-A0069.

## Example

### Load package and default parameters.

#### 1.  Install and load the package

     install.packages(pkg='devtools',repos='https://cran.r-project.org/')
     library(devtools)

#### 2. Install SimSI from GitHub

    install_github("CodeSimSI/SimSI", dependencies = TRUE, upgrade = "never")                   
     library(SimSI)                         

#### 3. Get default parameters

     p <- default_param()
     p

#### 4. To have a short description of each parameter

     show_param(p)

#### 5. To define new parameters

For example, SI is 10% of the observed phenotypic variance, 3 replicates.

     p2 <- modify_param(p,
                   pEsi = 0.1,
                   Rep = 3
                   )
      show_param(p2)

#### 6. To save the new version and reload the new parameter if it is needed
    save_param(p2, "p2.rds")
    p2 <- load_param("p2.rds")

#### 7. Simulation using p2 parameters using different selection strategies.
Similar to the ones reported in the manuscript (reference number HDY-26-A0069).

#### a) Simulate n independent replicates of the base population (n=param$Rep). 
    REP<- base_simulation(param=p2)

#### b) Simulate the scenario with all/specific selection strategy.

Requires indicating the object with replicates of the base population (REP) and the folder to save results.
If strategy =NULL, all selection strategies are simulated with the variances defined in the parameter file.
    run_one_scenario(REP,param=p2,strategy = NULL, out_dir="new")

#### c) Collect results.

Results are saved in list objects.
The function collect_results prepares a data frame with all the replicates of the base population and scenario simulated from the files in the folder ("new") and the replicates of the base population (REP).
Typically, the folder contains only the files related to the scenario simulated.
    out <- collect_results("new",REP)

#### d) Plot Results.
This code is similar to the one used to generate the plots in the manuscript (reference number HDY-26-A0069).

Traits and labels to be used (m from mean, v from variance)
    traits1  <- c( "mphen1New","mBV1","mBVP","mBVR","mInbr")
      
    traits2 <- c("vphen1New")
      
    ylabel1 <- c("Mean Phenotype Observed",
                   "Genetic Mean Focal Trait",
                   "Genetic Mean Performer Trait",
                   "Genetic Mean Receptor Trait",
                   "Mean Inbreeding")
                   
    ylabel2 <- c("Variance Phenotype Observed")

Average the result along the n (param$Rep) replicates

    all <- out$MET
      
    metodo <- c('mass','GR10','GR20', 'GR50','GR100')
      
    b_levels <- c("b1", "b2", "b3")

-------------------------------------------------------------------------------------------------------

Use parameter i to define the trait to be processed

Mean
      i=1
      m <- aggregate(all[,traits1[i]]~Gen+Method+Beta, data=all, mean)
      
      names(m)[4] <- traits1[i]

-------------------------------------------------------------------------------------------------------

Standard Deviation (At the end, it was not used in the plots) 

      v <- aggregate(all[,traits1[i]]~Gen+Method+Beta, data=all, var)
      
      v[,4] <- sqrt(v[,4])
      
      names(v)[4] <- 'SD'
      
      msd <- dplyr::left_join(m,v,by=c("Gen","Beta","Method"))
      
      msd[,4]<- round(msd[,4],2)
      
      msd[,5]<- round(msd[,5],3)
      
      msd <- msd[which(msd$Gen>0),]
      
      range(msd[,4])

-------------------------------------------------------------------------------------------------------

In the code, Gen 1 corresponds to the base population, and the simulation runs 11 generations.
Then it is subtracted by 1 to show the results, meaning that Gen 1 is the first obtained by selection.

      msd$Gen <- msd$Gen-1

-------------------------------------------------------------------------------------------------------

Definition of the colors for b (social environment parameter)

      col_b <- c(
        b1 = "#E31A1C",  # blue
        b2 = "#4D4D4D",
        b3 = "#3366CC"   # dark grey
      )

-------------------------------------------------------------------------------------------------------

Plot


      plot(NA, xlim=range(0:10), ylim=range(msd[,4]),xlab='Generation',
           ylab= ylabel1[1], axis=NULL, frame=FALSE)
      
      axis(side=1, at=seq(0,10,1), labels = TRUE)
      
      for (b in 1:3){ 
        lines(x=msd[which(msd$Method==metodo[1] & msd$Beta==b),'Gen'],
        
              y=msd[which(msd$Method==metodo[1] & msd$Beta==b),4],
        
              col=col_b[b], type='l',lwd = 3)
      }
      
      for (b in 1:3){
      
        lines(x=msd[which(msd$Method==metodo[2] & msd$Beta==b),'Gen'],
        
              y=msd[which(msd$Method==metodo[2] & msd$Beta==b),4],
              
              col=col_b[b], type='l', lty=4, lwd = 3)
      }
      
      for (b in 1:3){
      
        lines(x=msd[which(msd$Method==metodo[3] & msd$Beta==b),'Gen'],
        
              y=msd[which(msd$Method==metodo[3] & msd$Beta==b),4],
              
              col=col_b[b], type='b',pch=3,lwd = 2)
      }  
      
      legend(x=0, y=max(msd[,4]),title="Strategy",
      
             legend=c('Mass','10 Groups','20 Groups','50 Groups','100 Groups'),
      
             lty=c(1,4,1,1,1),pch=c(NA,NA,3,2,0),pt.bg='white',
             
             lwd=2.5,
             col=1,
             bty="n")
      
      legend(x=2.5, y=max(msd[,4]), title='Direction',
             
             legend=c('Competitive', 'Neutral', 'Collaborative'),
             pch=c(15,15,15),
             col=col_b, bty="n")
      
-------------------------------------------------------------------------------------------------------

#### e) Statistical analysis of the results.

The code is similar to that used to generate the supplementary tables in the manuscript (reference number HDY-26-A0069) and to evaluate whether pairwise contrasts were significantly different from zero. The code generates some tables in Word, which are saved in the directory file active in the console.

      all <- out$MET
      
      all$Gen <- all$Gen-1
      
      table(all$Method)
      
      metodo <- c('mass','GR10','GR20', 'GR50','GR100')
      
      traits1  <- c( "mphen1New","mBV1","mBVP","mBVR","mInbr")
      
      traits2 <- c("vphen1New")
      
      ylabel1 <- c("Mean Phenotype Observed",
                   "Genetic Mean Focal Trait",
                   "Genetic Mean Performer Trait",
                   "Genetic Mean Receptor Trait")
      
      ylabel2 <- c("Variance Phenotype Observed")

-------------------------------------------------------------------------------------------------------
P-Values for Means of the traits (i define the trait, g the generation to test) 

With the loop, all traits in vector traits1 are analyzed

      for (i in 1:length(traits1)){
      
        uno <- aggregate(all[,traits1[i]]~Gen+Method+Beta, data=all, mean)
        
        names(uno)[4] <- traits1[i]
        
        dos <- aggregate(all[,traits1[i]]~Gen+Method+Beta, data=all, var)
        
        dos[,4] <- sqrt(dos[,4])
        
        names(dos)[4] <- 'SD'
        
        msd <- dplyr::left_join(uno,dos,by=c("Gen","Beta","Method"))
        
        msd[,4]<- round(msd[,4],2)
        
        msd[,5]<- round(msd[,5],3)
        
        msd <- msd[which(msd$Gen>0),]
        
        msd$Gen <- msd$Gen-1
      
        #### Needed to save in case of using the loop, otherwise it is not needed
      
        anova <- data.frame()
        
        lsmean <- data.frame()  
        
        contrastes <- data.frame()  
        
        for(g in c(1,10)){      # Generation 1 and 10
        
          data <- all[all$Method!='BP' & all$Gen==g,c(traits1[i],"Rep","Method","Beta")]
          
          #### Model and test
          
          lmod_fix <-lm(data[,1] ~ factor(Rep) + Method + factor(Beta) + Method*factor(Beta) , data=data)
          
          #### ANOVA type III
        
          test1 <- data.frame(Gen=rep(g,4), Trait=rep(traits1[i],4), emmeans::joint_tests(lmod_fix))
          
          test1$p.value <- round(test1$p.value, 4)
          
          test1$Trait <- rep(traits1[i],4)
          
          #### LSMEANS 
          
          lsmeans_Model= emmeans::emmeans(lmod_fix,~Method:Beta)
          
          EMM <- multcomp::cld(lsmeans_Model, by = NULL,
                               Letters = letters, alpha = .05,
                               decreasing = TRUE, details = TRUE)$emmeans[c(1:3,6:8)]
          
          EMM <- EMM[order(EMM$emmean, decreasing=TRUE),]
          
          EMM$emmean <- round(EMM$emmean,4)
          
          EMM$lower.CL <- round(EMM$lower.CL,4)
          
          EMM$upper.CL <- round(EMM$upper.CL,4)
          
          EMM$Gen <- g
          
          
          #### Contrasts (decreasing order by estimate)
          
          COM <- multcomp::cld(lsmeans_Model, by = NULL,
                               Letters = letters, alpha = .05,
                               decreasing = TRUE, details = TRUE)$comparisons[c(1:2,5:6)]
          
          COM <- COM[order(COM$estimate, decreasing=TRUE),]
          
          COM$estimate <- round(COM$estimate,4)
          
          COM$t.ratio <- round(COM$t.ratio,4)
          
          COM$p.value <- round(COM$p.value,4)
          
          COM$Gen <- g
          
          anova <- rbind(anova, test1)
          
          lsmean <- rbind(lsmean,EMM)
          
          contrastes <- rbind(contrastes,COM)
        }
    
      -------------------------------------------------------------------------------------------------------
       
        #### To load into a Word document
        
            doc1 <- officer::read_docx()
            
            doc1 <- flextable::body_add_flextable(doc1, value = flextable(anova) |> autofit())
            
            doc1 <- officer::body_add_par(doc1, "")   
            
              To add the first table
            
          doc1 <- flextable::body_add_flextable(doc1, value = flextable(lsmean) |> autofit())
      
             To add a space between tables (optional)
             
          doc1 <- officer::body_add_par(doc1, "")   
          
             To add the second table
        
          doc1 <- flextable::body_add_flextable(doc1, value = flextable(contrastes) |> autofit())
      
             To save a docx file
           print(doc1, target = paste0("Table_",traits1[i],".docx"))
      }    
