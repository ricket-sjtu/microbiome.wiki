作为Python程序员，应该遵守以下几条基本规则：
- __Function__：定义函数时，使用`*args`和`**kwargs`允许函数接受任意的参数。
- __Tuples__：元组作为一种有效的将`List`拆分的方式；使用`_`作为占位符；不用临时变量就可以实现变量的交换。
- __Lists/Dicts__：使用列表/字典解析（list/dict comprehension）相比`for`更高效；使用`dict.get()`和`dict.set()`方法。
- __Str__：多使用`.format()`和`.join()`进行有效的字符串定义。
- __Class__：定义类的时候，使用`__`定义私有变量或私有函数（private）。
- __Generator__：在合适的时候尽量使用生成器，以便得到更高的执行效率。
- __Module__：编写模块进行封装。
- __Imports__：采用合适的`import`模式，而不是一股脑的`import *`。
- __Main__：使用`if __name__ == "__main__"`去调用`main()`函数。