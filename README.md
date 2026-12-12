# LMCAS Kernel

## 构建与安装

仓库根目录是完整 SDK 的构建入口。公开头文件位于 `include/lmcas/`，
实现位于 `src/`，测试与消费者位于 `tests/`，命令行工具位于 `tools/`。
生产库只有 `lmcas_kernel`、`lmmc_numeric`、`lmmc_decimal` 和 LMMP 的
`liblmmp`；另提供 `lmcas_cli`。需要 CMake 3.26、C11/C++17 编译器及
已检出的 `LMMC/LMMP`。测试另需 Python 3。

在本仓库根目录执行：

```sh
cmake --preset strict-debug
cmake --build --preset strict-debug
ctest --preset strict-debug
cmake --preset package
cmake --build --preset package
```

预设使用独立的 `build/sdk-*` 目录，不复用历史构建缓存。`package`
安装到 `build/sdk-package-install`；迁移时应使用新的安装前缀，
不能在旧 SDK 上覆盖安装后把残留头文件或库视为新 SDK 的内容。
上述命令是使用说明，不代表已完成本次变更的验证。

`BUILD_TESTING` 控制新 SDK 测试。静态库使用
`LMCAS_KERNEL_BUILD_SHARED=OFF`、`LMMC_DECIMAL_BUILD_SHARED=OFF`、
`LMMC_NUMERIC_BUILD_SHARED=OFF`；LMMP 汇编选择使用 `LMMP_ASM`。
LMMP 的嵌入构建由 LMMC 的 `cmake/LMMP.cmake` 管理，沿用父工程的工具链
和单配置或多配置生成器，直接编译上游原始源码。
不再接受旧 `LMCAS_BUILD_*`、`LMCAS_ENABLE_*`、`LMMC_BUILD_*` 等选项作为构建开关。
Linux sanitizer 预设以 `-O1` 保留 Debug 断言和调试信息，并控制十进制
运算的插桩成本。使用 GCC 配置 `linux-asan-ubsan` 时还需传入
`"-DLMMC_DECIMAL_TEST_PRELOAD=$(gcc -print-file-name=libasan.so)"`，
`linux-tsan` 对应 `libtsan.so`，供 Python 加载被检测的 Decimal 动态库。
预加载路径须指向实际共享库；若编译器返回链接器脚本，改用系统库目录中的
`libasan.so.N` 或 `libtsan.so.N`。

测试项、CTest 预设与 CI 命令均使用 `TIMEOUT=0`，测试运行至完成或人工取消。
CI 作业及验证脚本的显式限时已移除；托管运行器仍受平台自身的执行上限约束。

## 消费 SDK

```cmake
find_package(LMCASKernel CONFIG REQUIRED)
target_link_libraries(my_app PRIVATE LMCASKernel::kernel)
```

头文件位于 `lmcas/`，使用 `lmcas::Expression`、显式 `lmcas::Context`
和 `lmcas::Outcome<T>`。Decimal 与 Numeric 分别提供
`LMMCDecimal::decimal`、`LMMCNumeric::numeric`，头文件位于 `lmmc/`。
各模块自己的头文件安装清单、导出清单和包配置是唯一 SDK 来源。
`tests/package_consumer` 是 CAS 消费示例。

`semantics::elements_in_domain(value, domain, context)` 证明向量、矩阵和张量的
元素数域，不把未求值运算的操作数误当作结果元素。它逐项检查显式元素，
并使用运算的数域封闭规则与化简处理保留表达式；无法证明时返回
`Undetermined`，执行错误仍通过 `Outcome` 返回。`NumericExpressions`
接受标量和命题元素，不接受动态量；`Expressions` 接受任意表达式元素。
动态量的系数应单独检查，不能把整个量传给该接口。

有理原函数策略将已求出的部分与剩余被积函数分开保存。完整求值策略遇到
剩余项时交由部分结果策略保留 `Primitive`，使展开与分式合并按明确的
策略边界终止；原有定义域条件、残差校验和执行预算继续适用。

`Budget` 的默认值允许全部可表示的执行计数。调用方可显式限制步数、深度、
节点、展开项及整数位数，并通过 `Context::cancel()` 取消执行；执行失败由
`Outcome` 返回。

`calculus::evaluate_real(expression, context)` 对完整实值微积分请求精确求值，
返回 `semantics::Result`。求导条件回代到实际求值点，高阶求导保留原式孔洞；
自由参数条件随 `Conditional` 返回，图中仍有微积分义务时返回 `Unevaluated`。
显式复坐标请求使用已有复数接口；本入口对该请求返回 `InvalidArgument`。

原函数以 `D(F)=f` 和原式的实 C1 域认证候选。换元的驻点依据原式的局部
正则性处理，原式孔洞继续随结果保留。定积分按原式的连通区间和换元图划分；
无穷端点、可积端点及图的边界使用对应方向的极限，并验证每段的收敛性。

`lmcas/ode.hpp` 提供常系数线性、Euler 以及经典一阶 ODE 算法，
包括线性、可分离、齐次、Bernoulli、恰当方程和积分因子。
各入口提供其支持范围内的候选解及成立条件；结构识别负责算法选择。
数值 ODE 保留显式和隐式方法。

精确线性代数保留基本运算、行消元、线性方程组、LU、QR、Cholesky、
特征多项式、精确特征值、Moore–Penrose 伪逆、二次型及惯性。
数值 SVD、特征分解、有效秩、稀疏和矩阵自由求解由 LMMC Numeric 提供。
多项式保留有理系数任意阶精确求根、因式分解、Gröbner、FGLM、
消元及有限系统；符号参数求根支持线性和二次分层。

Decimal 的运算使用 quiet 入口和独立 status flags。
`lmmc_decimal_context_t` 保存精度、指数范围、舍入及 clamp；
每对象 allocator、失败原子性、NaN、Infinity、signed zero、
精确整数转换和科学计数法往返继续适用。

这是不兼容的 API/ABI 切换：不提供 `LMCAS::` 命名空间、旧平铺头文件、
`LMCASConfig.cmake`、`LMCASTargets.cmake`、`lmcas`/`lmmc` 目标或兼容别名；
旧数学实现不作为后备路径。下游必须重编译并迁移到新接口。
使用 `cmake -S . ...` 构建完整 SDK。`LMMC/cmake/check_package.py`
的 `--project kernel` 接受根目录构建；该工具重新构建、安装到临时目录、
迁移安装前缀并运行独立消费者，同时检查已安装库的导出符号。
历史实现、测试、基准程序和代码生成脚本已删除；已有构建产物保留。

## 许可证

详见 [LICENSE](LICENSE)。

## 贡献

- Lamina MP (LMMP) - Jecricho Knox - Lamina-dev
- Lamina CAS - Ziyang Bai - Lamina-dev
- All contributors are contributed to the Lamina project.
