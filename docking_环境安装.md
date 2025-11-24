## 🔹 1. 创建 conda 环境

```bash
conda create -n docking_env python=3.9
conda activate docking_env
```

---

## 🔹 2. 安装 AutoDock Vina

```bash
conda install -c bioconda autodock-vina
```

安装完成后测试：

```bash
vina --version
```

---

## 🔹 3. 安装 smina

```bash
conda install -c bioconda smina
```

测试：

```bash
smina --version
```

---

## 🔹 4. 安装 idock

```bash
conda install -c bioconda idock
```

测试：

```bash
idock --version
```

---

## 🔹 5. 检查是否都能共存

在 `docking_env` 环境下依次运行：

```bash
vina --version
smina --version
idock --version
```

都能正常显示版本号就说明 **同一个 conda 环境下三者可以共存** 

---

## 🔹 补充：如果要 GPU 加速

* **vina** 本身不支持 GPU（有第三方 Vina-GPU 分支，但不在 bioconda，要源码编译）。
* **smina** 一样默认 CPU。
* **idock** 支持 GPU，如果要 GPU 版本，你得从源码编译：

  ```bash
  git clone https://github.com/HongjianLi/idock.git
  cd idock
  mkdir build && cd build
  cmake .. -DUSE_CUDA=ON
  make -j
  ```

  然后把编译好的 `idock` 放到 conda 环境的 `bin/` 下。

---
