# Distributed Lags Using `mgcv` and `mvgam`


This tutorial is from Nicholas Clark on his blog GAMbler. This post can
be found
[here](https://ecogambler.netlify.app/blog/distributed-lags-mgcv/).

Here we will use `mgcv` to estimate parameters of nonlinear distributed
lag models. These models are used to describe simultaneously non-linear
and delayed functional relationships between a covariate and a response,
and are sometimes referred to as exposure-lag-response models.

## Set-up the Environment

Load the packages needed

``` r
library(mvgam)
library(tidyverse)
library(gratia)
library(viridis)
library(patchwork)
```

Add Clark’s custom `ggplot2` theme

``` r
theme_set(theme_classic(base_size = 12, base_family = 'serif') +
  theme(axis.line.x.bottom = element_line(colour = "black", linewidth = 1),
        axis.line.y.left = element_line(colour = "black", linewidth = 1)))
```

## Load the Data

We probably could use `portalr`, but Clark has his own data which we can
download and use.

``` r
# download.file('https://raw.githubusercontent.com/nicholasjclark/EFI_seminar/main/data/portal_data.csv',
#               destfile = "portal_data.csv")
portal_ts <- read.csv("portal_data.csv")
```

The data has a 12-month moving average for NDVI and a monthly average
minimum temperature (scaled to unit variance).

``` r
glimpse(portal_ts)
```

    Rows: 320
    Columns: 5
    $ captures  <int> 20, 2, 0, 0, NA, NA, NA, NA, 36, 5, 0, 0, 40, 3, 0, 1, 29, 3…
    $ time      <int> 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, …
    $ species   <chr> "DM", "DO", "PB", "PP", "DM", "DO", "PB", "PP", "DM", "DO", …
    $ ndvi_ma12 <dbl> -0.172144125, -0.172144125, -0.172144125, -0.172144125, -0.2…
    $ mintemp   <dbl> -0.79633807, -0.79633807, -0.79633807, -0.79633807, -1.33471…

We can see plenty of NA values in the capture data.

``` r
image(is.na(t(portal_ts |> arrange(desc(time)))), 
      axes = F, col = c("grey80", "darkred"))
axis(3, at = seq(0, 1, len = ncol(portal_ts)), labels = colnames(portal_ts))
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-5-1.png)

The `mvgam` package needs a `series` column that acts as a factor
indicator for the time series.

``` r
# use species column as "series" for mvgam
portal_ts <- portal_ts |> mutate(series = as.factor(species))
glimpse(portal_ts)
```

    Rows: 320
    Columns: 6
    $ captures  <int> 20, 2, 0, 0, NA, NA, NA, NA, 36, 5, 0, 0, 40, 3, 0, 1, 29, 3…
    $ time      <int> 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, …
    $ species   <chr> "DM", "DO", "PB", "PP", "DM", "DO", "PB", "PP", "DM", "DO", …
    $ ndvi_ma12 <dbl> -0.172144125, -0.172144125, -0.172144125, -0.172144125, -0.2…
    $ mintemp   <dbl> -0.79633807, -0.79633807, -0.79633807, -0.79633807, -1.33471…
    $ series    <fct> DM, DO, PB, PP, DM, DO, PB, PP, DM, DO, PB, PP, DM, DO, PB, …

``` r
# check the levels
levels(portal_ts$series)
```

    [1] "DM" "DO" "PB" "PP"

Now we can plot all of the time series (one for each series, AKA
species), using captures as our dependent variable.

``` r
plot_mvgam_series(data = portal_ts, y = "captures", series = "all")
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-7-1.png)

If we want more in-depth information about an individual series, we can
use the same function but specify which series specifically.

``` r
plot_mvgam_series(data = portal_ts, y = "captures", series = 1) # DM
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-8-1.png)

``` r
plot_mvgam_series(data = portal_ts, y = "captures", series = 2) # DO
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-8-2.png)

``` r
plot_mvgam_series(data = portal_ts, y = "captures", series = 3) # PB
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-8-3.png)

``` r
plot_mvgam_series(data = portal_ts, y = "captures", series = 4) # PP
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-8-4.png)

Inspect some associations between `log(captures + 1)` and minimum
temperature / NDVI moving average for each species to get a sense of how
their relative abundances vary over seasons and with varying habitat
conditions.

``` r
# DM first
portal_ts %>% 
  dplyr::filter(species == 'DM') %>%
  ggplot(aes(x = mintemp, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(title = 'DM',
       y = "log(captures)", 
       x = 'Minimum temperature') +
  
portal_ts %>% 
  dplyr::filter(species == 'DM') %>%
  ggplot(aes(x = ndvi_ma12, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(y = NULL, 
       x = 'NDVI moving average')
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-9-1.png)

``` r
# DO
portal_ts %>% 
  dplyr::filter(species == 'DO') %>%
  ggplot(aes(x = mintemp, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(title = 'DO',
       y = "log(captures)", 
       x = 'Minimum temperature') +
  
  portal_ts %>% 
  dplyr::filter(species == 'DO') %>%
  ggplot(aes(x = ndvi_ma12, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(y = NULL, 
       x = 'NDVI moving average')
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-10-1.png)

``` r
# PP
portal_ts %>% 
  dplyr::filter(species == 'PP') %>%
  ggplot(aes(x = mintemp, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(title = 'PP',
       y = "log(captures)", 
       x = 'Minimum temperature') +
  
  portal_ts %>% 
  dplyr::filter(species == 'PP') %>%
  ggplot(aes(x = ndvi_ma12, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(y = NULL, 
       x = 'NDVI moving average')
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-11-1.png)

``` r
# PB
portal_ts %>% 
  dplyr::filter(species == 'PB') %>%
  ggplot(aes(x = mintemp, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(title = 'PB',
       y = "log(captures)", 
       x = 'Minimum temperature') +
  
  portal_ts %>% 
  dplyr::filter(species == 'PB') %>%
  ggplot(aes(x = ndvi_ma12, y = log(captures + 1))) +
  geom_point() +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 12),
              col = 'darkred', fill = "#A25050") +
  labs(y = NULL, 
       x = 'NDVI moving average')
```

![](distributed_lags_mgcv_files/figure-commonmark/unnamed-chunk-12-1.png)
