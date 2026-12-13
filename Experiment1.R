##Table 1 
for (m in list(c(254,46,277,23), c(242,58,260,40), c(242,58,254,46), c(260,40,277,23))) {
  t <- chisq.test(matrix(m, 2, byrow=TRUE), correct=FALSE)
  print(c(chi2 = unname(t$statistic), p = t$p.value, p_bonf = min(1, 4*t$p.value)))
}

chk <- function(m, k = 4) {
  t <- suppressWarnings(chisq.test(matrix(m, ncol = 2, byrow = TRUE), correct = FALSE))
  c(chi2 = unname(t$statistic), df = unname(t$parameter),
    p = t$p.value, p_bonf = min(1, k * t$p.value))
}

chk(c(242,58,  260,40,  254,46,  277,23), k = 1)  

## lax coding
chk(c(53,188,  241,19,  0,254,  277,0), k = 1)  
chk(c(53,188,  0,254))                          
chk(c(241,19,  277,0))                         

## strict coding
chk(c(25,147,  239,16,  0,221,  276,0), k = 1)  
chk(c(25,147,  0,221))                          
chk(c(239,16,  276,0))                          

## Table 4
chk(c(64,177,  29,225), k = 1)                  


## Appendix
chk <- function(m, k = 4) {
  t <- suppressWarnings(chisq.test(matrix(m, ncol = 2, byrow = TRUE), correct = FALSE))
  c(chi2 = unname(t$statistic), df = unname(t$parameter),
    p = t$p.value, p_bonf = min(1, k * t$p.value))
}

chk(c(180,50,  244,14,  211,43,  276,1), k = 1)  
chk(c(180,50,  211,43))                         
chk(c(244,14,  276,1))                           
chk(c(180,50,  244,14))                         
chk(c(211,43,  276,1))                         
