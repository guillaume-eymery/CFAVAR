library(readxl)
library(boot)
library(tsDyn)
library(vars)
library(ggplot2)
library(patchwork)

### VARIABLES ###
FILE_XLSX <- "large_favar_dataset.xlsx"
DATA_SHEET <- "raw"
VAR_DESC_SHEET <- "variable_description"
data <- read_excel(FILE_XLSX, sheet = DATA_SHEET)
var_desc <- read_excel(FILE_XLSX, sheet = VAR_DESC_SHEET)

# Transformeansation function
transform_data <- function(data_raw, transf_codes) {
  trans_data <- data.frame(matrix(nrow = nrow(data_raw), ncol = 0))
  for (i in seq_len(nrow(transf_codes))) {
    var  <- transf_codes$Variable[i]
    code <- as.numeric(transf_codes$Transfer_Code[i])
    x <- data_raw[[var]]
    if (code == 1) {
      trans_data[[var]] <- c(NA, diff(x))
    } else{
      lx <- suppressWarnings(log(x))
      lx[!is.finite(lx)] <- NA
      trans_data[[var]] <- c(NA, diff(lx))
    }
  }
  return(trans_data)
}

data_transf <- transform_data(data, var_desc)
data_transf_omit <- na.omit(data_transf)
data_s <- na.omit(scale(data_transf[,1:dim(data_transf)[2]], center = TRUE, scale = TRUE))
pc_all = prcomp(data_s, center=FALSE, scale.=FALSE, rank. = 3)
# summary(pc_all)
C = pc_all$x # saving the principal components
slow_vars <- c(
  "CPIAUCSL",
  "CPILFESL",
  "CUSR0000SEHA",
  "CUUR0000SETA01",
  "CUSR0000SETA02",
  "CUSR0000SAF11",
  "CPIENGSL",
  "CUSR0000SAM2",
  "CHNCPIALLMINMEI",
  "PPIACO",
  "WPU0911",
  "PCU325211325211",
  "WPU101707",
  "PCUOMFGOMFG",
  "PCU325325",
  "WPUSI012011",
  "PCU311311",
  "PCU325412325412",
  "PCU483111483111",
  "PPIIDC",
  "WPU012",
  "PCU482111482111",
  "WPU0561",
  "HOUST",
  "TOTALSL",
  "RETAILIMSA",
  "BUSINV",
  "PCEDG",
  "PCEPI",
  "PCE",
  "PCES",
  "USTRADE",
  "TTLCONS",
  "ALTSALES",
  "AUINSA",
  "UNDCONTSA",
  "CES4300000001",
  "CES4348400001",
  "USFIRE",
  "RMFSL",
  "MSPNHSUS")
data_slow = data_s[, slow_vars]
pc_slow = prcomp(data_slow, center=FALSE, scale.=FALSE, rank. = 3)
F_slow = pc_slow$x

reg = lm(C ~ F_slow + data_s[,"INDPRO"])
#summary(reg)
F_hat = C - data.matrix(data_s[,"INDPRO"])%*%reg$coefficients[4,] # cleaning and saving F_hat

data_var = data.frame(F_hat,"INDPRO" = data_s[,"INDPRO"])
var = VAR(data_var, p = 6)
summary(var)

irf_point = irf(var, n.ahead = 39, impulse = "INDPRO", response = "INDPRO", boot = FALSE)
impulse_sd <- 1
scale <- impulse_sd/(irf_point$irf$INDPRO[1])# Shock size of 10 basis points
# Computing Loading Factors
reg_loadings = lm(data_s ~ 0 + F_hat + data_s[,"INDPRO"])
loadings = reg_loadings$coefficients
# head(reg_loadings$coefficients)
#summary(reg_loadings)
#### BOOTSTRAPING ########

R = 200 # Number of simulations
nvars = length(variables) # Number of variables
nsteps = 40 # numbers of steps

IRFs = array(c(0,0,0), dim = c(nsteps,nvars,R))

var = lineVar(data_var, lag = 6, include = "const")
for(j in 1:R){    
    data_boot = VAR.boot(var, boot.scheme ="resample")
    var_boot = VAR(data_boot, lag = 6)
    irf1 = irf(var_boot, n.ahead = 39, impulse = "INDPRO", boot = FALSE, ortho = FALSE)
    for(i in 1:nvars){
        IRFs[,i,j] = (irf1$irf$INDPRO %*% matrix(loadings[1:4, i]))*(-scale)
        }
} ## Boot simulations done

# Extract the quantiles of IRFs we are interested: 90% confidence intervals in BBE
Upper = array(c(0,0), dim = c(nsteps, nvars))
for(k in 1:nsteps){
    for(i in 1:nvars){
        Upper[k,i] = quantile(IRFs[k,i,], probs = c(0.95), na.rm = TRUE)[1]
        }
}
Lower = array(c(0,0), dim = c(nsteps, nvars))
for(k in 1:nsteps){
    for(i in 1:nvars){
        Lower[k,i] = quantile(IRFs[k,i,], probs = c(0.05), na.rm = TRUE)[1]
        }
}
IRF = array(c(0,0), dim = c(nsteps, nvars))
for(k in 1:nsteps){
    for(i in 1:nvars){
        IRF[k,i] = quantile(IRFs[k,i,], probs = c(0.5), na.rm = TRUE)[1]
        }
}
rm(var_boot)
rm(IRFs)
# Clean the column names (remove leading/trailing whitespace)
colnames(var_desc) <- trimws(colnames(var_desc))

# Get the list of variables that exist in both the description file and data_s
available_vars <- var_desc$Variable[var_desc$Variable %in% colnames(data_s)]
# Filter the description dataframe to only include variables present in data_s
var_desc_filtered <- var_desc[var_desc$Variable %in% available_vars, ]
# Extract the components for variables that exist in data_s
variables <- match(var_desc_filtered$Variable, colnames(data_s))
transf_code <- var_desc_filtered$Transfer_Code
variable_names <- var_desc_filtered$Description

# Remove any NA values (variables in description but not in data_s)
valid_indices <- !is.na(variables)
variables <- variables[valid_indices]
transf_code <- transf_code[valid_indices]
variable_names <- variable_names[valid_indices]

windows()
# Change plot size to 15 x 10
options(repr.plot.width=12, repr.plot.height=8)

par(mfrow=c(5,4), 
   mar = c(2, 2, 2, 2))

for(i in variables){
    index = which(variables == i)
    if(transf_code[index] == 5){
        plot(cumsum(IRF[,i]), type ='l',lwd=2, main = variable_names[index],
             ylab= "", xlab="Steps", ylim=range(cumsum(Lower[,i]),cumsum(Upper[,i])),
             cex.main=1.8, cex.axis=1.3)
        lines(cumsum(Upper[,i]), lty=2, col="red")
        lines(cumsum(Lower[,i]), lty=2, col="red")
        abline(h=0)
    }
    else{
        plot(IRF[,i], type ='l',lwd=2, main = variable_names[index],
             ylab= "", xlab="Steps", ylim=range((Lower[,i]),(Upper[,i])),
             cex.main=1.8, cex.axis=1.3)
        lines((Upper[,i]), lty=2, col="red")
        lines((Lower[,i]), lty=2, col="red")
        abline(h=0)  
    }
}

pdf("IRF_Plots.pdf", width = 12, height = 10)

par(mfrow=c(6,4), mar = c(3, 3, 2, 1), mgp = c(1.5, 0.5, 0))

for(j in seq_along(variables)) {
    i <- variables[j]
    index <- which(variables == i)
    
    if(transf_code[index] == 5){
        plot(cumsum(IRF[,i]), type ='l', lwd=2, main = variable_names[index],
             ylab= "", xlab="Steps", ylim=range(cumsum(Lower[,i]), cumsum(Upper[,i])),
             cex.main=0.9, cex.axis=0.8)
        lines(cumsum(Upper[,i]), lty=2, col="red")
        lines(cumsum(Lower[,i]), lty=2, col="red")
        abline(h=0)
    } else {
        plot(IRF[,i], type ='l', lwd=2, main = variable_names[index],
             ylab= "", xlab="Steps", ylim=range(Lower[,i], Upper[,i]),
             cex.main=0.9, cex.axis=0.8)
        lines(Upper[,i], lty=2, col="red")
        lines(Lower[,i], lty=2, col="red")
        abline(h=0)  
    }
}

dev.off()

# Create a PDF file for all variables' data vs fitted plots
pdf("Data_vs_Fitted_Plots.pdf", width = 12, height = 10)

# Calculate layout - adjust rows and columns as needed
n_vars <- length(variables)
plots_per_page <- 4
total_pages <- ceiling(n_vars / plots_per_page)

for(page in 1:total_pages) {
    # Determine which variables to plot on this page
    start_idx <- (page - 1) * plots_per_page + 1
    end_idx <- min(page * plots_per_page, n_vars)
    
    # Set up layout for current page
    if((end_idx - start_idx + 1) >= 4) {
        par(mfrow = c(2, 2), mar = c(4, 4, 3, 2), mgp = c(2, 0.8, 0))
    } else if((end_idx - start_idx + 1) == 3) {
        par(mfrow = c(2, 2), mar = c(4, 4, 3, 2), mgp = c(2, 0.8, 0))
    } else if((end_idx - start_idx + 1) == 2) {
        par(mfrow = c(1, 2), mar = c(4, 4, 3, 2), mgp = c(2, 0.8, 0))
    } else {
        par(mfrow = c(1, 1), mar = c(4, 4, 3, 2), mgp = c(2, 0.8, 0))
    }
    
    for(j in start_idx:end_idx) {
        i <- variables[j]
        var_name <- variable_names[j]
        
        # Create plot for each variable
        plot(data_s[, i], type = "l", ylab = "", xlab = "Time", 
             main = var_name, lwd = 2, cex.main = 0.9)
        lines(fitted(reg_loadings)[, i], lty = 2, col = "red", lwd = 2)
        
        # Add legend
        legend("topleft", legend = c("Data", "Predicted by PC"), 
               lty = 1:2, col = c("black", "red"), 
               box.lty = 0, cex = 0.8, bg = "white")
    }
    
    # Add page number
    mtext(paste("Page", page, "of", total_pages), side = 1, outer = TRUE, 
          line = -1.5, cex = 0.8)
}

dev.off()


# Get the VAR point estimates
hor = 60
var = VAR(data_var, p = 13)
irf_point = irf(var, n.ahead = hor, boot = FALSE)

# Get IRFs for all of X we are interested in, Dimensions: (hor, key_nvars)
# Find loadings
results = summary(reg_loadings) 

key_nvars = length(variables)
irf_X_pc1 = array(c(0,0), dim=c(hor+1, key_nvars))
irf_X_pc2 = array(c(0,0), dim=c(hor+1, key_nvars))
irf_X_pc3 = array(c(0,0), dim=c(hor+1, key_nvars))
irf_X_fyff = array(c(0,0), dim=c(hor+1, key_nvars))

for(i in 1:key_nvars){
    irf_X_pc1[,i] = irf_point$irf$PC1 %*% matrix(loadings[1:4, variables[i]])
    irf_X_pc2[,i] = irf_point$irf$PC2 %*% matrix(loadings[1:4, variables[i]])
    irf_X_pc3[,i] = irf_point$irf$PC3 %*% matrix(loadings[1:4, variables[i]])
    irf_X_fyff[,i] = (irf_point$irf$UStarCH) %*% matrix(loadings[1:4, variables[i]])
    }

# Get the IRFs squared and accumulate them
psi2_pc1 = array(0, dim = key_nvars)
psi2_pc2 = array(0, dim = key_nvars)
psi2_pc3 = array(0, dim = key_nvars)
psi2_fyff = array(0, dim = key_nvars)

for(i in 1:key_nvars){
    for(j in 1:hor){
        psi2_pc1[i] = psi2_pc1[i] + irf_X_pc1[j,i]^2
        psi2_pc2[i] = psi2_pc2[i] + irf_X_pc2[j,i]^2
        psi2_pc3[i] = psi2_pc3[i] + irf_X_pc3[j,i]^2
        psi2_fyff[i] = psi2_fyff[i] + irf_X_fyff[j,i]^2    
    }
}
var_total= array(0, dim = key_nvars)
var_fac= array(0, dim = key_nvars)
var_e= array(0, dim = key_nvars)

for(i in 1:key_nvars){
    var_fac[i] = psi2_pc1[i] + psi2_pc2[i] + psi2_pc3[i] + psi2_fyff[i]
    var_total[i] = psi2_pc1[i] + psi2_pc2[i] + psi2_pc3[i] + psi2_fyff[i] + results[[variables[i]]]$sigma^2
    var_e[i] = results[[variables[i]]]$sigma^2
}

table = data.frame("PC1" = round((psi2_pc1),3), "PC2" = round((psi2_pc2),3), "PC3" = round((psi2_pc3),3), "Tariff Rates" = round((psi2_fyff),3),
                  "Factor_Y_total" = round(var_fac,3) ,"e" = round((var_e),3), "Total" = round(var_total,3))
row.names(table) = variable_names
table

# Replicating Table I in BBE (2005) - 3 Factors and Y = Tariffs Rates
r2 = array(0, dim = key_nvars)
for(i in 1:key_nvars){
    r2[i] = results[[variables[i]]]$r.squared
    }

table2 = data.frame("Variables" = variable_names, "Contribution" = round((psi2_fyff/var_total),3), "R-squared" = round(r2,3))
table2
