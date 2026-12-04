# 把训练站发到微信里

学生打开课程网址就能做题。下面的操作由维护课程的老师或家长在电脑上做一次。网站首页在 `docs/index.html`，以后加课仍然使用同一个网址。

## 一、先在电脑上打开看一遍

打开“终端”，粘贴下面三行。第一行把操作范围定在成品文件夹里，后两行会验算题目、检查资料并更新发布用的文件。

```sh
cd "/Users/shenyujie/初中竞赛教培/AI训练成品"
.venv/bin/python pipeline/verify_math.py
.venv/bin/python pipeline/build_site.py
```

看到全部通过后，可以直接在浏览器打开发布目录里的 `docs/index.html`。本地预览需要保留完整的 `docs` 文件夹。

如果要用 HTTP 预览，可以启动本机服务器。

```sh
.venv/bin/python -m http.server 8765 --bind 127.0.0.1 -d docs
```

用电脑浏览器打开 [本机预览](http://127.0.0.1:8765/)，点第 1 期第 1 讲。试着展开一道题的第一层提示，再点一道带数轴图的题，检查放大后能看清刻度。看完回到终端，同时按 Control 和 C 关闭预览。

## 二、建一个空仓库，把成品传上去

1. 登录 GitHub，在右上角的“＋”菜单选 **New repository**。名称可填 `math-training`。个人免费账号使用 **Public**（公开）。创建时让 README、.gitignore 和许可证选项都保持空白。点击 **Create repository**。
2. 复制新仓库页面上的 HTTPS 地址，通常是 `https://github.com/你的用户名/math-training.git`。
3. 回到同一个终端，执行下面几行。`git init` 仅第一次运行。这几行会建立本地仓库，并列出准备上传的文件。

```sh
cd "/Users/shenyujie/初中竞赛教培/AI训练成品"
git init -b main
git add -- .gitignore data docs pipeline coze_doubao_prompt.md README_上线与扩充指南.md
git status --short
```

4. 清单里应当能看到 `docs/index.html`、图片、公式字体、数据和制作脚本。整本 PDF、`_staging/` 与 `.venv/` 由已有忽略规则留在电脑上。执行下列命令时，把第二行引号里的整段地址换成第 2 步复制的地址。

```sh
git commit -m "上线第1期第1讲 有理数与数轴"
git remote add origin "https://github.com/你的用户名/math-training.git"
git push -u origin main
```

如果首次提交时提示 “Author identity unknown”，在当前仓库设置自己的提交署名后，重新执行 `git commit`。把下面引号中的文字换成你自己的信息，邮箱可用 GitHub 账户提供的隐私邮箱。

```sh
git config user.name "你的署名"
git config user.email "你的提交邮箱"
```

上传时按 Git 客户端提示登录。完成后刷新仓库网页，在最外层就能看到 `docs` 文件夹。发布目录的位置会在下一步选定。[GitHub 官方建站说明](https://docs.github.com/zh/pages/getting-started-with-github-pages/creating-a-github-pages-site)

## 三、让学生可以点开网址

在**这个仓库**的 **Settings → Pages** 页面，找到 **Build and deployment**。在 **Source** 选择 **Deploy from a branch**，分支选 **main**，文件夹选 **/docs**，点击 **Save**。回到这个页面，等到出现 **Visit site** 后点开并复制网址。发布可能需要约十分钟。[GitHub 官方发布目录说明](https://docs.github.com/zh/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site) [GitHub 官方建站说明](https://docs.github.com/zh/pages/getting-started-with-github-pages/creating-a-github-pages-site)

如果仓库叫 `math-training`，学生的网址通常形如 `https://你的用户名.github.io/math-training/`。把 **Visit site** 打开的完整地址发到微信“文件传输助手”。这个网页公开可访问，刷题进度保存在访问它的设备和浏览器中。

## 四、关掉代理，用手机微信实测

1. 在手机上断开 VPN，并关闭代理工具的连接。先关闭 Wi-Fi，用普通移动数据打开微信里的课程网址。若学校主要使用 Wi-Fi，再切回该 Wi-Fi，确认其网络设置中的代理已关闭，用同一条链接复测。
2. 从“课程地图”进入《有理数与数轴》。首页会显示本讲总题数与四色分层。L1 原版筑基、L2 讲义拓展、L3 联赛一试计入常规进度；L4 二试附加是选做题。其他待开讲次显示即将更新。点开一题检查分数、负号与数轴刻度，点图查看大图。
3. 点第一层提示，自己做一步，再依次展开第二层和解析。点“加入错题本”，退出网页，再从同一微信链接进入错题本，检查刚才那一题是否还在。
4. 打开“拓展加油站”，选择一个拓展点，进入其三道配套练习。另点“二试附加”试做一题，留意选做题会单独记录。点一道题的复制按钮，到豆包或 DeepSeek 对话框长按粘贴，检查题目完整后再发送。如果浏览器弹出可选文字，长按并全选复制。
5. 在错题本导出学习记录，保留备份。需要换设备时，在新设备打开同一站点，使用导入功能恢复，再核对掌握和错题标记。

首页显示 404 时，先检查网址末尾的仓库名，再检查发布目录里是否有 `docs/index.html`。在仓库 **Actions** 中打开最新的 Pages 发布记录可以查看是否已完成。若电脑可访问、手机暂时打不开，用另一个国内网络重试，并记录运营商、网址和时间，便于定位访问问题。

## 五、下一讲做好后如何更新

按仓库中的 [单讲扩充步骤和数据模板](pipeline/ADD_LECTURE_TEMPLATE.md) 准备新课与配图，补齐对应的验算，再回到项目目录执行第一节的两条检查命令。预览无误后，把新的制作资料和发布文件一起提交。

```sh
git add -- data docs pipeline
git status --short
git commit -m "更新训练课程"
git push
```

发布完成后，学生重新打开原来的课程网址即可。题库的原稿在 `data/`，网页读取 `docs/data/` 的生成副本；修改题目时编辑原稿，再运行制作脚本。教师给豆包或扣子配置长期带练规则时，可直接使用 [苏格拉底教练提示词](coze_doubao_prompt.md)。
