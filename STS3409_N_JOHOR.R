library(shiny)
library(bslib)
library(ggplot2)
library(dplyr)
library(lubridate)
library(plotly)
library(DT)
library(numDeriv)

# Data preparation
climate <- read.csv('johor_climate.csv', skip = 12, na.strings = '-999')
climate <- climate %>% rename(Year = YEAR, Temperature = T2M,
                              Precipitation = PRECTOTCORR, WindSpeed = WS10M, Humidity = RH2M) %>%
  mutate(Date = as.Date(paste0(Year, '-01-01')) + DOY - 1,
         Month = month(Date, label = TRUE),
         Season = case_when(month(Date) %in% c(11,12,1,2,3) ~ 'Northeast Monsoon',
                            month(Date) %in% 5:9 ~ 'Southwest Monsoon', TRUE ~ 'Inter-monsoon')) %>% arrange(Date)

# Distribution definitions: optimize on log scale for positive parameters
model <- function(x, dist) {
  switch(dist,
         Normal = list(names=c('Mean','Variance'), positive=c(FALSE,TRUE),
                       start=c(mean(x),var(x)), d=function(y,p) dnorm(y,p[1],sqrt(p[2]),log=TRUE),
                       q=function(u,p) qnorm(u,p[1],sqrt(p[2])), cdf=function(y,p) pnorm(y,p[1],sqrt(p[2]))),
         Gamma = list(names=c('Shape','Rate'), positive=c(TRUE,TRUE),
                      start=c(mean(x)^2/var(x),mean(x)/var(x)), d=function(y,p) dgamma(y,p[1],rate=p[2],log=TRUE),
                      q=function(u,p) qgamma(u,p[1],rate=p[2]), cdf=function(y,p) pgamma(y,p[1],rate=p[2])),
         Weibull = list(names=c('Shape','Scale'), positive=c(TRUE,TRUE),
                        start=c(2,mean(x)), d=function(y,p) dweibull(y,p[1],p[2],log=TRUE),
                        q=function(u,p) qweibull(u,p[1],p[2]), cdf=function(y,p) pweibull(y,p[1],p[2])),
         Beta = list(names=c('Alpha','Beta'), positive=c(TRUE,TRUE),
                     start=c(2,2), d=function(y,p) dbeta(y,p[1],p[2],log=TRUE),
                     q=function(u,p) qbeta(u,p[1],p[2]), cdf=function(y,p) pbeta(y,p[1],p[2])))
}

fit_mle <- function(x, dist) {
  m <- model(x,dist)
  decode <- function(z) { z[m$positive] <- exp(z[m$positive]); z }
  z0 <- m$start; z0[m$positive] <- log(z0[m$positive])
  nll <- function(p) -sum(m$d(x,p))
  objective <- function(z) { v <- suppressWarnings(nll(decode(z))); if(is.finite(v)) v else 1e100 }
  opt <- optim(z0, objective, method='BFGS', control=list(reltol=1e-12,maxit=1000))
  p <- decode(opt$par)
  if(opt$convergence != 0) stop('Optimization did not converge.')
  H <- numDeriv::hessian(objective,opt$par)
  J <- diag(ifelse(m$positive,p,1),2)
  info <- solve(J) %*% H %*% solve(J)
  if(any(eigen(info,symmetric=TRUE,only.values=TRUE)$values <= 0)) stop('Information matrix is not positive definite.')
  se <- sqrt(diag(solve(info)))
  score <- -numDeriv::grad(objective,opt$par)/diag(J)
  dimnames(info) <- list(m$names,m$names)
  list(m=m,p=p,z=opt$par,objective=objective,decode=decode,nll=nll,
       info=info,se=se,score=score,loglik=-opt$value)
}

# Profile likelihood: re-optimize the other parameter at each fixed value
profile_ci <- function(f,i) {
  j <- 3-i; center <- f$z[i]; target <- qchisq(.95,1)
  profile <- function(v) {
    fn <- function(w) { z <- f$z; z[i] <- v; z[j] <- w; f$objective(z) }
    o <- optim(f$z[j],fn,method='BFGS',control=list(reltol=1e-12,maxit=500))
    if(o$convergence != 0) stop('Profile optimization failed.')
    2*(o$value + f$loglik)-target
  }
  step <- max(f$se[i]/ifelse(f$m$positive[i],f$p[i],1),1e-6)
  endpoint <- function(direction) {
    edge <- center + direction*step
    for(k in 1:25) {
      if(profile(edge)>=0) {
        root <- uniroot(profile,sort(c(center,edge)),tol=1e-8)$root
        return(if(f$m$positive[i]) exp(root) else root)
      }
      edge <- center + (edge-center)*2
    }
    NA_real_
  }
  c(endpoint(-1),endpoint(1))
}

# Visual theme (presentation only)
climate_colours <- c(Temperature='#F59E0B', Precipitation='#3B82F6',
                     WindSpeed='#10B981', Humidity='#8B5CF6')

ui <- page_navbar(title='Johor Climate Analytics',
                  fillable=FALSE,
                  theme=bs_theme(version=5, bootswatch='flatly', primary='#164E63',
                                 secondary='#0F766E', bg='#F0F7FA', fg='#183B4B'),
                  header=tags$head(tags$style(HTML("
                    .navbar { background: linear-gradient(100deg,#164E63,#0F766E) !important; }
                    .navbar .nav-link, .navbar-brand { color: #FFFFFF !important; }
                    .navbar .nav-link.active { color: #A7F3D0 !important; border-bottom-color: #A7F3D0 !important; }
                    .card { background: #FFFFFF; border: 1px solid #DCE8ED; border-radius: 14px; box-shadow: 0 3px 12px rgba(22,78,99,.07); }
                    .card { flex-shrink: 0; }
                    .card-header { background: #E0F2F1; color: #164E63; font-weight: 600; }
                    .sidebar { background: #EAF5F7 !important; }
                    .table thead th { background: #164E63; color: white; }
                    .table tbody tr:nth-child(even) { background: #F0F7FA; }
                    h2 { color: #164E63; font-weight: 700; }
                  "))),
                  sidebar=sidebar(title='Analysis settings',
                                  selectInput('variable','Climate variable',c('Temperature','Precipitation','WindSpeed','Humidity')),
                                  selectInput('season','Season',c('All','Northeast Monsoon','Southwest Monsoon','Inter-monsoon')),
                                  selectInput('distribution','Distribution',c('Normal','Gamma','Weibull','Beta')),
                                  helpText('Gamma and Weibull require positive values. Beta uses humidity divided by 100.'),
                                  helpText('Intervals assume independent observations; daily climate data may be autocorrelated.')),
                  nav_panel('Overview',h2('Interactive Maximum Likelihood Estimation'),
                            p('Johor Bahru area, Malaysia | NASA POWER MERRA-2 | 2000–2024'),
                            layout_columns(value_box('Daily observations',nrow(climate),theme='primary'),value_box('Climate variables',4,theme=value_box_theme(bg='#0F766E',fg='white')),value_box('Years',25,theme=value_box_theme(bg='#7C3AED',fg='white'))),
                            p('Objectives: explore seasonal climate patterns, estimate distribution parameters by MLE, compare confidence intervals and assess model fit.'),
                            card(card_header('Dataset'),DTOutput('data_table'))),
                  nav_panel('Data Explorer',card(card_header('Descriptive statistics'),tableOutput('summary')),
                            layout_columns(card(card_header('Histogram'),plotlyOutput('histogram', height='340px')),card(card_header('Time series'),plotlyOutput('timeseries', height='340px'))),
                            card(card_header('Monthly trends'),plotlyOutput('seasonal', height='340px'))),
                  nav_panel('MLE Engine',card(card_header('Model sample'),textOutput('sample_note')),
                            card(card_header('MLE and score at the optimum'),tableOutput('mle_table'),verbatimTextOutput('loglik')),
                            card(card_header('Score equations'),verbatimTextOutput('equations')),
                            card(card_header('Log-likelihood contours'),plotOutput('likelihood', height='340px', fill=FALSE))),
                  nav_panel('Inference',card(card_header('Observed Fisher information'),tableOutput('fisher')),
                            card(card_header('95% Wald and profile likelihood intervals'),tableOutput('confidence'),
                                 p('Wald intervals can extend beyond parameter bounds. Both methods use an independence working assumption. NA profile endpoints indicate numerical failure, not a valid interval.'))),
                  nav_panel('Diagnostics',layout_columns(card(card_header('Fitted density'),plotOutput('density', height='340px', fill=FALSE)),
                                                         card(card_header('Q-Q plot'),plotOutput('qqplot', height='340px', fill=FALSE))),
                            layout_columns(card(card_header('CDF comparison'),plotOutput('cdf', height='340px', fill=FALSE)),
                                           card(card_header('Full daily series autocorrelation'),plotOutput('acf', height='340px', fill=FALSE))),
                            card(card_header('Quantile residual analysis'),
                                 p('Quantile residuals should approximately follow a standard Normal distribution if the marginal model fits. Seasonal filtering does not remove temporal dependence. Positive-only models exclude zero observations.'),
                                 layout_columns(plotOutput('residual_time', height='340px', fill=FALSE),plotOutput('residual_qq', height='340px', fill=FALSE)),
                                 plotOutput('residual_hist', height='340px', fill=FALSE))))

server <- function(input,output,session) {
  plot_colour <- reactive({ unname(climate_colours[input$variable]) })
  observeEvent(input$variable, {
    updateSelectInput(session,'distribution',selected=switch(input$variable,
                                                             Temperature='Normal',Precipitation='Gamma',WindSpeed='Weibull',Humidity='Beta'))
  })
  filtered <- reactive({ if(input$season=='All') climate else filter(climate,Season==input$season) })
  raw <- reactive({ x <- filtered()[[input$variable]]; x[is.finite(x)] })
  sample <- reactive({
    x <- raw(); dist <- input$distribution
    if(dist=='Beta') {
      validate(need(input$variable=='Humidity','Beta is enabled for relative humidity only.'))
      x <- x/100
      validate(need(all(x>0 & x<1),'Beta requires humidity strictly between 0 and 100%.'))
    }
    if(dist %in% c('Gamma','Weibull')) {
      validate(need(all(x>=0),'This distribution cannot model negative values.'))
      x <- x[x>0]
    }
    validate(need(length(x)>2 && var(x)>0,'Insufficient nonconstant data.'))
    x
  })
  fit <- reactive({ x <- sample(); tryCatch(fit_mle(x,input$distribution),error=function(e) validate(need(FALSE,conditionMessage(e)))) })
  output$data_table <- renderDT(datatable(climate,options=list(pageLength=10,scrollX=TRUE)))
  output$summary <- renderTable({ x<-raw(); data.frame(N=length(x),Mean=mean(x),Median=median(x),Variance=var(x),SD=sd(x),Min=min(x),Max=max(x)) },digits=4)
  output$histogram <- renderPlotly(ggplotly(ggplot(filtered(),aes(x=.data[[input$variable]]))+geom_histogram(bins=35,fill=plot_colour(),color='white')+theme_minimal()))
  output$timeseries <- renderPlotly({ d<-filtered(); d$segment<-cumsum(c(TRUE,diff(d$Date)!=1)); ggplotly(ggplot(d,aes(Date,.data[[input$variable]],group=segment))+geom_line(color=plot_colour())+theme_minimal()) })
  output$seasonal <- renderPlotly(ggplotly(ggplot(filtered(),aes(Month,.data[[input$variable]]))+geom_boxplot(fill=plot_colour(),color='#164E63',alpha=.75)+theme_minimal()))
  output$sample_note <- renderText({ x<-sample(); paste('Used:',length(x),'of',length(raw()),'valid selected observations.',if(length(x)<length(raw())) 'Zeros excluded: conditional positive-value model only.' else '',if(input$distribution=='Beta') 'Humidity modeled as a proportion.' else '') })
  output$mle_table <- renderTable({ f<-fit(); data.frame(Parameter=f$m$names,Estimate=f$p,Score=f$score) },digits=6)
  output$loglik <- renderPrint({ f<-fit(); cat('Maximized log-likelihood:',f$loglik,'\nScore values should be close to zero.\n'); cat(switch(input$distribution, Normal='Log-likelihood: sum(log Normal density)', Gamma='Log-likelihood: n*a*log(b) - n*lgamma(a) + (a-1)*sum(log(x)) - b*sum(x)', Weibull='Log-likelihood: n*log(k/s) + (k-1)*sum(log(x/s)) - sum((x/s)^k)', Beta='Log-likelihood: -n*lbeta(a,b) + (a-1)*sum(log(x)) + (b-1)*sum(log(1-x))'), '\n') })
  output$equations <- renderText({ switch(input$distribution,
                                          Normal='v = variance\nU_mu = sum(x-mu)/v\nU_v = -n/(2v) + sum((x-mu)^2)/(2v^2)',
                                          Gamma='a = shape; b = rate\nU_a = n*log(b) - n*digamma(a) + sum(log(x))\nU_b = n*a/b - sum(x)',
                                          Weibull='k = shape; s = scale; r = x/s\nU_k = n/k + sum(log(r)) - sum(r^k*log(r))\nU_s = (k/s)*(sum(r^k)-n)',
                                          Beta='a = alpha; b = beta\nU_a = n*(digamma(a+b)-digamma(a)) + sum(log(x))\nU_b = n*(digamma(a+b)-digamma(b)) + sum(log(1-x))') })
  output$likelihood <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2));  f<-fit(); sz<-f$se/ifelse(f$m$positive,f$p,1); a<-seq(f$z[1]-4*sz[1],f$z[1]+4*sz[1],length.out=45); b<-seq(f$z[2]-4*sz[2],f$z[2]+4*sz[2],length.out=45); z<-outer(a,b,Vectorize(function(u,v) -f$objective(c(u,v))-f$loglik)); contour(if(f$m$positive[1]) exp(a) else a,if(f$m$positive[2]) exp(b) else b,z,xlab=f$m$names[1],ylab=f$m$names[2],main='Relative log-likelihood',levels=c(-16,-8,-4,-2,-.5),col=c('#CBD5E1','#94A3B8','#14B8A6','#0F766E','#164E63'),lwd=2); points(f$p[1],f$p[2],pch=19,col='#E11D48') })
  output$fisher <- renderTable({ fit()$info },rownames=TRUE,digits=4)
  output$confidence <- renderTable({ f<-fit(); ci<-t(sapply(1:2,function(i) tryCatch(profile_ci(f,i),error=function(e) c(NA_real_,NA_real_)))); data.frame(Parameter=f$m$names,Estimate=f$p,SE=f$se,Wald_L=f$p-qnorm(.975)*f$se,Wald_U=f$p+qnorm(.975)*f$se,Profile_L=ci[,1],Profile_U=ci[,2]) },digits=5)
  output$density <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2));  x<-sample(); f<-fit(); hist(x,probability=TRUE,breaks=35,col=adjustcolor(plot_colour(),alpha.f=.65),border='white',main='Histogram and fitted density',xlab=if(input$distribution=='Beta') 'Humidity (proportion)' else input$variable); curve(exp(f$m$d(x,f$p)),add=TRUE,col='#E11D48',lwd=2) })
  output$qqplot <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2));  x<-sample(); f<-fit(); plot(f$m$q(ppoints(length(x)),f$p),sort(x),pch=16,cex=.4,col=plot_colour(),xlab='Theoretical quantiles',ylab='Observed quantiles',main='Q-Q plot'); abline(0,1,col='#E11D48',lwd=2) })
  output$cdf <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2));  x<-sample(); f<-fit(); plot(ecdf(x),main='Empirical vs fitted CDF',xlab=if(input$distribution=='Beta') 'Humidity (proportion)' else input$variable,ylab='Probability',verticals=TRUE,do.points=FALSE,col=plot_colour(),lwd=2); curve(f$m$cdf(x,f$p),add=TRUE,col='#E11D48',lwd=2); legend('bottomright',c('Empirical','Fitted'),col=c(plot_colour(),'#E11D48'),lty=1,bty='n') })
  output$acf <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2));  x<-climate[[input$variable]]; validate(need(all(is.finite(x)) && all(diff(climate$Date)==1),'ACF requires complete consecutive daily data.')); acf(x,main='Full daily series ACF',col=plot_colour(),lwd=2,ci.col='#E11D48') })
  # Quantile residuals, using the same observations as the fitted model
  residual_data <- reactive({
    x <- sample(); f <- fit(); d <- filtered()
    keep <- is.finite(d[[input$variable]])
    if(input$distribution %in% c('Gamma','Weibull'))
      keep <- keep & d[[input$variable]] > 0
    dates <- d$Date[keep]
    validate(need(length(dates)==length(x),'Residual dates do not match model sample.'))
    u <- f$m$cdf(x,f$p)
    # Avoid infinite residuals from numerical CDF endpoints
    u <- pmin(pmax(u,1e-15),1-1e-15)
    data.frame(Date=dates, Residual=qnorm(u))
  })
  output$residual_time <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2)); 
    d <- residual_data()
    plot(d$Date,d$Residual,pch=16,cex=.45,col=adjustcolor(plot_colour(),alpha.f=.55),
         xlab='Date',ylab='Quantile residual',main='Residuals vs time')
    abline(h=0,col='#E11D48',lwd=2)
    abline(h=c(-2,2),col='#64748B',lty=2)
  })
  output$residual_qq <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2)); 
    r <- residual_data()$Residual
    qqnorm(r,pch=16,cex=.5,col=plot_colour(),main='Normal Q-Q plot of residuals')
    abline(0,1,col='#E11D48',lwd=2)
  })
  output$residual_hist <- renderPlot({
    par(mar=c(4.2,4.2,3,1.2)); 
    r <- residual_data()$Residual
    hist(r,probability=TRUE,breaks=35,col=plot_colour(),border='white',
         main='Quantile residual distribution',xlab='Quantile residual')
    curve(dnorm(x),add=TRUE,col='#E11D48',lwd=2)
    legend('topright','Standard Normal reference',col='#E11D48',lty=1,lwd=2,bty='n')
  })

}
shinyApp(ui,server)

