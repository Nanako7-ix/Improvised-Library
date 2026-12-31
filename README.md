# Improvised-Library

[算法模板（main.md）](main.md)

## 验证

模板仍然只在 main.md 中维护一份。CI 按标题提取已登记的 C++ 代码块，生成临时头文件，再编译并运行 examples/ 和 tests/ 中对应的程序。

本地运行（Python 3、GCC 14，C++23，无需第三方 Python 包）：

```sh
CXX=g++-14 python3 scripts/verify.py
```

也可以使用 PATH 中的 g++：

```sh
python3 scripts/verify.py
```

目前覆盖 exgcd、Miller–Rabin、Pollard–Rho、因数分解及因数枚举。其他模板还没有登记测试；CI 通过不代表整个 main.md 已验证。Markdown 中的数学推导同样需要人工审阅。

## 添加使用示例 / 测试

1. 在 [scripts/verify.py](scripts/verify.py) 的 GROUPS 中登记一组模板标题（每个标题对应唯一的四级标题及一个 C++ 代码块；存在依赖时按顺序登记）。
2. 在 examples/ 和 tests/ 中分别创建同名 C++ 文件，include 生成的同名头文件。例如 [examples/number_theory.cpp](examples/number_theory.cpp)。
3. 编写可以独立运行的断言或对拍。编译失败、运行失败、超时和 UBSan 报错都会使 CI 失败。

## 添加 Hack 数据

欢迎提交能使现有模板出错的反例。数论测试包含小范围暴力对拍和使用独立实现核对的固定数据；新增数据时请注明参考答案的来源（例如直接计算、试除、SymPy）。

- [tests/cases/primality.txt](tests/cases/primality.txt)：每行 `n expected`，expected 为 0 或 1。
- [tests/cases/factorization.txt](tests/cases/factorization.txt)：每行 `n k p1 e1 ... pk ek`，k 为不同质因子的数量，质因子的顺序不限。例如 `360 3 2 3 3 2 5 1`。
- 两种文件均允许空行和以 # 开头的整行注释。也可以直接在 tests/ 的代码中增加新的断言。

PR 和 master 分支的 push 会触发 GitHub Actions。可在 Actions 页面查看结果，也可以手动运行 workflow。
