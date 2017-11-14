# Multivariate Hypothesis Testing
___

## Mahalanobis distance



## Hotelling's $T^2$-test

The purpose of Hotelling's $T^2$-test is testing for whether there is sigiciant difference in central tendency (multivariate mean) $\mathbf{\mu_1 - \mu_2}$ between two samples with __normal distribution $\mathbf{X_1} \sim N(\mathbf{\mu_1}, \mathbf{\Sigma_1})$__ and $\mathbf{X_2} \sim N(\mathbf{\mu_2}, \mathbf{\Sigma_2})$.
$$
H_0: \mathbf{\mu_1} = \mathbf{\mu_2}
$$

### How to conduct the test?
Test statistic is simply computed based on the __Mahalanobis distance__ between two sample means:
$$
T^2 = \frac{n_1n_2}{n}(\mathbf{\bar{x}_1} - \mathbf{\bar{x}_2})^TS^{-1}(\mathbf{\bar{x}_1} - \mathbf{\bar{x}_2})
$$
where $S$ is the pooled covariance matrix:
$$
S = \frac{(n_1-1)S_1 + (n_2-1)S_2}{n_1+n_2-2}
$$
- If $H_0$ is true, there should be no difference between the two means and $T^2 = 0$;
- Due to random sampling, $T^2 > 0$ even if $H_0$ is true, so how large does $T^2$ need to be if we reject $H_0$?

#### R function
- `ICSNP::HotellingsT2()`
- `Hotelling::hotelling.test()`

#### Significance testing
$T^2$ can be converted into an $F$ statistic under $H_0$:
$$
F = \frac{n-k-1}{k(n-2)}T^2 \sim F_{k, n-k-1}
$$
where $k$ is the number of variables and $n$ is the sample size.

A significant $p$-value mean that at least one of the variables, or some combination of the variables, differs significantly between two samples.

If desired, we can do _post hoc t-test_ with _type-I error correction_.


### Assumptions
- The two samples have equal variance-covariance matrices.
- Both the two samples follow multivariate normal distribution.
- Two samples are independent.

### Testing the assumptions
As with the t-test, Hotelling's $T^2$-test is robust to the deviations (particularly non-normality), so a graphical approach is best, although there are specific statistical tests for each:
- __Levene's test__ for __unequal variance__: `car::leveneTest()`
- __Box's M-test__ for __unequal covariance__: `biotools::bioM()`

<font color=red>Note: These tests are best run only if you are specifically testing a hypothesis of equality of variance or covariance (especially for Box's M-test, since it is very sensitive to non-normality, so usually gives significant $p$-value)</font>.

## Reporting the results of Hotelling's $T^2$-test
1. The means of all variables in the two sample (possibly in a table if many; may also want to display data graphically)
2. The test name
3. The value of the $T^2$ statistic
4. The $F$-statistic and its two degrees of freedom values
5. The $p$-value

Here is an example:
> Temperature and chlorophyll content did NOT differ significantly between the two habitats (Hotelling's $T^2$-test: $T^2=3.41$, $F(1, 79)=1.76$, $p=0.23$)