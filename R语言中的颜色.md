## 1. 基本颜色
```R
palette()
```
列出常用的8种默认的基本颜色，这些颜色包括
```
[1] "black"   "red"     "green3"  "blue"    "cyan"    "magenta" "yellow"  "gray"
```
这样，我们就可以在绘图中直接使用这些颜色即可：
```
pie(rep(1,8), col=palette(), border=palette(), labels=palette(), main="palette")
```

### 1.1 重新定义`palette()`颜色体系
例如，我们可以执行`palette(rainbow(10))`可重新定义调色板的默认颜色：
```
par(mfrow = c(1, 2), mai=c(0.1,0.1,0.5,0.1))
palette(rainbow(10))
pie(rep(1, 20), col=palette(), border=palette(), labels=rep(palette(), 2), main="palette(rainbow(10))")
palette(gray(0:12 / 12))
pie(rep(1,12), col=palette(), border = palette(), labels = palette(), main = "palette(gray(0:8/12))")
```
若要恢复默认的颜色设置，只需要运行：
```
palette("default")
```


