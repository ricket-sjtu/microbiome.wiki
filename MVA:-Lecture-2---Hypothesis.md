# Multivariate Hypothesis Testing
___

## Mahanobis distance



## Hotelling's $T^2$-test

The purpose of Hotelling's $T^2$-test is testing for whether there is sigiciant difference in central tendency (multivariate mean) $\mathbf{\mu_1 - \mu_2}$ between two samples with __normal distribution $\mathbf{X}_1 \sim N(\mathbf{\mu_1}, \mathbf{\Sigma_1})$__.
$$
H_0: \mathbf{\mu_1} = \mathbf{\mu_2}
$$

### Assumptions
- The two samples have equal variance and equal covariance.
- Both the two samples follow multivariate normal distribution.
- The samples are independent.

### Testing the assumptions
As with the t-test, Hotelling's $T^2$-test is robust to the deviations (particularly non-normality), so a graphical approach is best, although there are specific statistical tests for each:
- __Levene's test__ for __unequal variance__
- __Box's M-test__ for __unequal covariance__

<font color=red>Note: These tests are best run only if you are specifically testing a hypothesis of equality of variance or covariance (especially for Box's M-test, since it is very sensitive to non-normality, so usually gives significant $p$-value)</font>.