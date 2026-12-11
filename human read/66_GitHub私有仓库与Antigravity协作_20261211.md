# GitHub 私有仓库与 Antigravity 协作

## 1. 本次配置位置与范围

已在当前开发工程根目录添加 [README](../README.md) 与 [.gitignore](../.gitignore)。根目录是 `E:/DeskTop/主要科研/stack - aviation`；不要在 `deliverables`、旧源码快照或打包模板目录中执行下面的首次初始化命令。

这一选择让 Codex 正在编辑的当前文件直接进入 Git 管理。先前 08:31 冻结学习包保持原样，作为阶段参考；没有把它覆盖到当前工程。当前源码已包含后续水批量/并行入口。

本次只配置文档和忽略规则，没有在当前工程初始化 Git、创建提交、建立远程仓库或上传文件。已确认本机可调用 Git 和 GitHub CLI（`gh`）；登录状态由用户执行下一节确认。

## 2. 推荐工作方式

本地 Codex 修改当前工程 → 本地检查并更新说明 → 用户提交并推送私有 GitHub → Antigravity 的独立克隆拉取 → 只读学习/审查 → 将意见交回本地处理。

Antigravity 可以把本地文件夹或 Git checkout 作为项目文件夹，因此可以直接阅读克隆后的源码。这里不使用 Gemini 网页版“导入代码”的快照流程；不要套用那一流程的文件数量、容量或更新方式。[Antigravity 项目说明](https://antigravity.google/docs/projects/)

若 Codex 与 Antigravity 在同一电脑，也可打开同一个目录；为了让学习讨论基于已经提交的版本，本方案采用两个目录：原工程用于编辑，另一个克隆用于阅读。不在两个目录分别维护互不关联的源码副本，更新通过 Git 传递。

## 3. 登录 GitHub

在 PowerShell 执行：

```powershell
Set-Location -LiteralPath 'E:\DeskTop\主要科研\stack - aviation'
git --version
gh --version
gh auth login --hostname github.com --git-protocol https --web
gh auth setup-git
```

按浏览器提示完成本人 GitHub 账号登录。若已经登录，可先执行 `gh auth status`，确认正在使用的账号。

## 4. 初始化、检查待上传内容

仅当该目录还没有 Git 仓库时执行 `git init`：

```powershell
git init -b main
git status --short
git add --dry-run .
```

`--dry-run` 只预览。预期源码、Markdown、说明图、标定小输入和四个明确保留的 MAT 会进入仓库；`calibration_results`、`openloop_runs`、`deliverables`、`packaging/work_*`、大 MAT 与日志不会进入。

确认后暂存并查看统计：

```powershell
git add .
git diff --cached --stat
git diff --cached --name-only
```

首次提交如果提示缺少身份，在当前仓库设置自己的显示名称和 GitHub 邮箱，然后再提交；不必改全局设置：

```powershell
git config user.name '你的显示名称'
git config user.email '你的GitHub邮箱或GitHub提供的noreply邮箱'
```

上面两项须替换为本人信息，不要把占位文字直接提交。随后执行：

```powershell
git commit -m "Initialize PEMFC model and documentation"
```

初始化、暂存和首次提交的顺序依据 [GitHub 官方迁移说明](https://docs.github.com/en/migrations/importing-source-code/using-the-command-line-to-import-source-code/adding-locally-hosted-code-to-github)。

## 5. 创建私有仓库并上传

以下命令在当前登录账号下创建名为 `pemfc-aviation-model` 的私有仓库，并推送刚才的提交。名称可先替换成自己的未占用名称：

```powershell
gh repo create pemfc-aviation-model --private --source=. --remote=origin --push
gh repo view --json nameWithOwner,isPrivate,url
```

检查返回的 `isPrivate` 为 `true`。这是实际创建和上传命令，不是预览。参数含义见 [GitHub CLI 官方文档](https://cli.github.com/manual/gh_repo_create)。

如果你已经在 GitHub 网页创建了仓库，就不要再次运行 `gh repo create`。网页创建时选 **Private**，不勾选初始化 README、.gitignore 或 License；本地已经有这些文件。复制该空仓库的 HTTPS 地址后执行：

```powershell
git remote add origin 'https://github.com/你的用户名/你的仓库名.git'
git remote -v
git push -u origin main
```

“网页建仓库”和“gh repo create”二选一；已经配置 origin 时先核对 `git remote -v`，不要重复添加。

## 6. 让 Antigravity 读取：独立本地克隆

在用于阅读的电脑上准备 Git 和能访问私有仓库的 GitHub 登录。可以使用与第 3 节相同的 `gh auth login` / `gh auth setup-git`。然后在一个已有父目录下克隆，目标子目录必须尚未存在。下面示例把阅读副本放到用户目录下，请替换仓库用户名：

```powershell
Set-Location -LiteralPath $HOME
gh repo clone '你的用户名/pemfc-aviation-model' 'pemfc-aviation-review'
Set-Location -LiteralPath './pemfc-aviation-review'
git rev-parse HEAD
git status --short
```

在 Antigravity 中创建/选择一个本地项目，把刚克隆的 `pemfc-aviation-review` 文件夹加入项目。若使用的版本显示“Open Folder/打开文件夹”或 workspace 入口，选择同一个克隆目录。新会话使用本地目录模式即可；无需为只读学习创建另一份工作树。[项目文件夹与模式](https://antigravity.google/docs/projects/)

选择可用的 Gemini 模型，把 README 最后的“只读审查”提示发给它。第一次让它核对实际读取：

1. 报告 Git 提交编号，列出是否存在未提交改动。
2. 指出 `pemfc_water_batch.m` 的函数签名，以及 `Output_V.m` 调用它的位置。
3. 指出 Pt 气侧和膜侧边界分别在哪个函数实现。
4. 读取 `human read/64_水模型热启动并行与断点迁移_20261211.md`，区分已完成短段检查与未完成全剖面验证。

这能确认它读到了具体内容和正确版本。无需为了源码阅读安装 MATLAB；实际运行模型仍由具备 MATLAB 环境的本地或服务器承担。

## 7. 可选：Antigravity 云端直接关联仓库

如果你的账号/版本提供 Remote Agents，可在项目选择器中选 **Remote → GitHub Repositories**，按 OAuth 流程关联 GitHub，再选择私有仓库；也可在远程项目的 Resources 中添加 GitHub。官方文档说明，远程会话会克隆并挂载关联仓库。该功能有账号、套餐及逐步开放条件，具体以实际入口为准。[Remote Agents 官方说明](https://antigravity.google/docs/remote-agents/)

这个方式不需要自己在阅读电脑克隆。每轮仍应要求报告当前提交编号；不要仅凭仓库已关联就假定正在阅读最新推送。本方案的默认操作是第 6 节，本地克隆路径更容易与当前开发版本逐项核对。

## 8. 后续同步

Codex 完成一轮修改后，在开发目录检查并提交本轮实际改动。应同时包含对应模型说明，具体文件由本轮任务决定：

```powershell
git status --short
git diff
git add -- '本轮修改的源码文件.m' 'human read/本轮对应说明.md'
git diff --cached --stat
git commit -m "Describe this model or documentation change"
git push
git rev-parse HEAD
```

`git add` 中的路径是占位示例，替换为真实文件。将最后输出的提交编号作为本轮审查基线。

在 Antigravity 的阅读克隆目录：

```powershell
git status --short
git pull --ff-only
git rev-parse HEAD
```

先确认没有意外改动，再拉取。若 fast-forward 被拒绝或有本地修改，先检查原因，不执行强制重置或覆盖。然后要求 Antigravity 重新读取本轮变化的文件；文件更新不会自动纠正聊天里已有的旧结论。

## 9. 忽略规则与证据管理

`.gitignore` 不删除本地文件，也不是文件访问权限。它主要控制尚未被跟踪的文件是否进入 Git；已经跟踪的文件不会因为新增忽略规则就自动退出版本管理。[GitHub 忽略规则说明](https://docs.github.com/en/get-started/git-basics/ignoring-files)

这里保留三个压缩机 MAT 和一个短衰退强迫 fixture，避免一律忽略 MAT 后无法运行。论文原始库、批量结果和冻结包默认不上传；模型说明中已有的历史链接可能指向这些本地证据。需要给 Antigravity 看结果时，选取对应 CSV/JSON/图及来源说明，放入明确的轻量证据目录后再提交，不能把完整结果目录强制加入。

`.gitignore` 不保证 Antigravity 只能读取或不能修改；“只读”提示表达本轮分工。若启用 Antigravity Strict Mode，官方说明其会遵守 `.gitignore` 并限制工作区外访问，被忽略的本地论文/结果可能无法直接读取。[Antigravity 设置说明](https://antigravity.google/docs/settings/)

本次只对 README 链接和 Git 忽略结果做文件级检查；没有创建远程仓库、实测账号授权、推送或启动 Antigravity 会话，也没有重跑 MATLAB 模型。

实际检查使用临时 Git 元数据，未在工程根目录创建 `.git`：预计首次上传 505 个文件、约 22.9 MiB；4 个指定 MAT 输入全部保留；18 个必要路径、14 类排除样例及 README/本指南的 30 处本地文件链接检查通过。原始记录保存在本地 `packaging/work_github_review/verification.json`，该临时目录也被忽略。统计是检查时的状态，后续新增文件仍以 `git add --dry-run .` 的实际预览为准。
