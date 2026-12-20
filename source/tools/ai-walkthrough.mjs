// Offline onboarding. Shared executable examples keep tool names, inputs and units identical across locales.
const escape = value => value.replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;');
const prose = s => escape(s).replace(/\[\[(.+?)\]\]/g, '<code dir="ltr">$1</code>');
const code = s => '<pre dir="ltr"><code>' + escape(s) + '</code></pre>';
const plan = `{
  "format": "aether.plan.v1",
  "sample": "Hydrogen",
  "charge": 0, "multiplicity": 1,
  "steps": [
    {"task":"scan","pair":[1,2],"start":0.5,"end":1.55,"points":8},
    {"task":"sp","method":"rhf","basisSet":"sto-3g"},
    {"task":"sp","method":"mp2","basisSet":"sto-3g"},
    {"task":"vqe"},
    {"task":"sqd","shots":4096,"seed":123}
  ]
}`;
const cli = `node bridge/aether.cjs tools
echo '{"sample":"Water","method":"mp2"}' | node bridge/aether.cjs calculate`;
const mcp = `{
  "jsonrpc": "2.0",
  "id": 1,
  "method": "tools/call",
  "params": {
    "name": "aether_calculate",
    "arguments": {"sample":"Water","method":"mp2"}
  }
}`;
const spectrum = `from bridge.sdk import Aether

api = Aether(timeout=180)
peaks = api.photo(sample="Formaldehyde", roots=5)["states"]
for s in sorted(peaks, key=lambda x: -x["oscillatorStrength"]):
    print(s["label"], round(s["energyEV"], 4),
          round(s["oscillatorStrength"], 6))`;
const preview = `import aether_research as ae
from getpass import getpass

p = ae.Project(session=getpass("Aether session: "))
print(p.inspect()["machine"], p.methods.available(), p.budget())
h2 = p.molecule.from_xyz("H 0 0 0\\nH 0 0 0.74", name="H2")
flow = (p.workflow("H2")
        .step("geom", h2.spec(task="optfreq", pyscf={"stability":"both"}))
        .step("sp", h2.spec(method="pbe0", basis="def2-svp"),
              after="geom", when="minimum", use_geometry=True))
print(flow.preflight())`;
const run = `flow.submit()
print(flow.id)
state = flow.wait(timeout=900)
for n in state["nodes"]:
    print(n["key"], n["status"], n.get("reason"))
    if n["status"] == "done":
        job = flow.job(n["key"])
        print(job.result().get("energy"), job.validate())`;

export function walkthrough(lang='en') {
  const source = Object.hasOwn(copy, lang) ? copy[lang] : copy.en;
  const parts = source.trim().split(/\r?\n\s*\r?\n/).map(s=>s.trim().split(/\r?\n/).map(x=>x.trim()));
  if (parts.length !== 6 || parts.some((p,i)=>p.length!==[5,4,4,4,4,4][i] || p.some(s=>!s))) {
    throw Error('Missing AI walkthrough paragraph in ' + lang);
  }
  const [chat, json, tools, photo, session, record] = parts;
  const section = (items, ...content) => '<section><h2>'+escape(items[0])+'</h2>'+content.join('')+'</section>';
  const p = s => '<p>'+prose(s)+'</p>';
  const app = (path,label) => '<a data-app href="./Aether.html#run='+path+'">'+escape(label)+'</a>';
  return [
    section(chat,
      p(chat[1]),
      code(chat[2]+' [AETHER_WEB_URL]#run=CH2O/photo'),
      '<p>'+app('CH2O/photo',chat[3])+'</p>',
      p(chat[4])),
    section(json,
      p(json[1]), code(plan), p(json[2]), p(json[3])),
    section(tools,
      p(tools[1]), code(cli), p(tools[2]), code(mcp), p(tools[3])),
    section(photo,
      p(photo[1]), code(spectrum), p(photo[2]), p(photo[3])),
    section(session,
      p(session[1]), code(preview), p(session[2]), code(run), p(session[3])),
    section(record,
      p(record[1]), p(record[2]),
      '<p><a data-guide href="./how-to-make-aether-package.html">'+escape(record[3])+'</a></p>')
  ].join('\n');
}

const copy = {
  en: `
Start a calculation from chat
A chat assistant can prepare a link. You open it to run Aether on your device. For a custom study, review a JSON plan. For direct access to results, connect a local agent with MCP or use Python.
Return one clickable Markdown link to run a vertical excitation calculation for formaldehyde in Aether. Use this URL without changes.
Calculate CH₂O excitations
If the URL contains a placeholder, get the local link from [[Research → Run from chat… → Copy link instructions]]. Keep Aether.exe or [[node bridge/links.cjs]] running on that computer. Results stay in Aether until you share them. Never put private coordinates or session keys in links.

Compare four methods on H₂
Under [[Research → Run from chat… → Advanced · JSON plans]], paste this plan. Select [[Review plan]], check charge, multiplicity and units, then select [[Run locally]].
The scan moves atom 2 at eight distances in Å. The remaining steps use the original 0.740 Å geometry. Compare the RHF, MP2 and ideal VQE energies in Ha with −1.11675931, −1.12989738 and −1.13728383. This checks the STO-3G model. Record the seed and shots for SQD.
Check [[complete]] and each row’s [[ok]]. Execution stops at the first failed step. Inspect its error and fix the input before rerunning. A plan accepts either [[sample]] or [[xyz]]. Its [[pair]] numbering starts at 1.

Connect an agent to local tools
From [[source/]] in the GitHub checkout or the extracted folder containing [[bridge/aether.cjs]], list the schemas and test water in PowerShell 7 or Bash with Node.js.
For an MCP client, set the command to [[node]] and pass the absolute path to [[bridge/aether.cjs]] followed by [[mcp]] as separate arguments. After initialization, inspect [[tools/list]]. Here is a complete [[tools/call]] request for the same calculation.
Expect [[energy]] near −74.99851975 Ha. Check [[isError]] first. Read [[structuredContent]] if present or decode [[content[0].text]] as JSON. If the tool is missing, check the path and restart the client. The default server works independently of the screen.

Find the strongest transition
Use Python 3.9+ and Node.js in an extracted desktop or kit folder containing [[bridge/sdk.py]]. This wrapper is absent from the source checkout. The script ranks five singlet CIS transitions by oscillator strength.
For this geometry, S₁ lies near 4.306 eV and is nearly dark. S₃ is the strongest of these five at 12.373 eV with f ≈ 0.308. These vertical excitations depend on the geometry and basis. Check the state character and compare with a larger basis before assigning an experimental peak.
If [[AetherError]] occurs, read the message and check the sample name, spin and basis size. Document any change of model.

Share a workflow with Job Center
Start Job Center with PySCF on the same PC. An MCP client with a private [[AETHER_SESSION]] can add [[--project]] after [[mcp]] and call [[aether_session]] with [[{"op":"inspect"}]]. For Python 3.10+ with [[aether_research]] installed, enter the private session at the prompt.
Review both estimates and the permitted CPU, memory and time. In the same Python session, submit once when authorized. The PBE0 single point uses the optimized structure only if frequencies, gradient, spin and SCF stability support a candidate minimum.
A timeout can leave the workflow running. Check [[p.jobs()]] and [[flow.snapshot()]] before retrying. Read [[flow.job("geom").log()]] if the first job started and failed. Record skipped steps.

Preserve the evidence
Use [[Download study · ZIP]] for the browser plan. Keep the input, coordinates, results, warnings and version. Confirm convergence, units and citations in the draft. Review any data leaving the machine, including tool responses sent to an AI service.
Extend an analysis with a tested package. Check its source, dependencies and license. Treat external submissions, charges and publication as separate actions requiring authorization.
Build and test an Aether Package
`,
  ja: `
チャットから計算を始める
チャットにリンクを作ってもらい、開くと手元の端末で計算が始まります。独自の手順を実行するときは JSON 計画を、AI が結果を直接読み取るときはローカルの MCP 接続や Python を使います。
ホルムアルデヒドの垂直励起を Aether で計算します。次の URL をそのまま使い、クリックできる Markdown リンクを一つだけ返してください。
CH₂O の励起状態を計算する
URL に仮の文字列が残っていれば、[[研究 → チャットから実行… → リンク用の依頼文をコピー]] で端末用のリンクを取得し、その PC で Aether.exe か [[node bridge/links.cjs]] を起動しておきます。計算結果はチャットに自動送信されません。未公開の座標やセッションキーは URL に含めないでください。

H₂ で四つの手法を比べる
[[研究 → チャットから実行… → 詳細設定・JSON で実行]] に次の計画を貼り付けます。[[内容を確認]] で電荷、多重度、単位を確かめてから [[端末で一括実行]] を選びます。
原子 2 を動かし、結合距離を Å 単位で 8 点走査します。以降は元の 0.740 Å に戻り、RHF、MP2、理想 VQE の順に約 −1.11675931、−1.12989738、−1.13728383 Ha が目安です。これは STO-3G モデルでの動作確認です。SQD の乱数種とショット数も記録します。
[[complete]] と各行の [[ok]] を確認します。最初の失敗で処理が止まるので、該当行のエラーを読み、入力を修正して再実行します。[[sample]] と [[xyz]] の指定はどちらか一方です。[[pair]] の原子番号は 1 から始まります。

ローカルのツールに AI を接続する
Node.js を用意し、展開した Aether Kit のルートで PowerShell 7 または Bash から引数の定義を確認します。次の行では水の計算を試します。
MCP クライアントのコマンドを [[node]] にして、[[bridge/aether.cjs]] の絶対パス、[[mcp]] の順に別々の引数を渡します。初期化後に [[tools/list]] を確認します。次は同じ計算を依頼する [[tools/call]] の全文です。
[[energy]] は約 −74.99851975 Ha です。まず [[isError]] を確認し、[[structuredContent]] があれば読みます。なければ [[content[0].text]] を JSON として解析します。ツールが見つからなければパスを確認してクライアントを再起動します。既定のサーバーは画面とは独立して動きます。

最も強い遷移を見つける
Kit のルートで Python 3.9 以上と Node.js を使います。CIS の一重項遷移を五つ求め、振動子強度の大きい順に並べます。
この構造では S₁ は約 4.306 eV でほぼ禁制です。五つのうち最も強い S₃ は 12.373 eV、f ≈ 0.308 です。垂直励起は構造や基底に依存します。実験ピークを帰属する前に状態の性質を調べ、大きな基底でも比較します。
[[AetherError]] が出たらメッセージを読み、試料名、スピン、基底サイズを確認します。計算モデルを変更した場合は記録します。

Job Center と計算手順を共有する
同じ PC で PySCF を有効にして Job Center を開きます。MCP は非公開の環境変数 [[AETHER_SESSION]] を設定し、[[mcp]] の後ろに [[--project]] を付けると、[[aether_session]] に [[{"op":"inspect"}]] を渡せます。次は [[aether_research]] 導入済みの Python 3.10 以上で、専用 URL を対話入力する例です。
両段階の見積もりと、許可された CPU、メモリ、時間を確認します。許可された範囲で同じ Python セッションから一度だけ投入します。振動数、勾配、スピン、SCF 安定性から極小の候補と判定された場合に限り、最適化後の構造で PBE0 の一点計算が進みます。
待ち時間を超えても計算は続くことがあります。再投入の前に [[p.jobs()]] と [[flow.snapshot()]] を確認します。最初のジョブが開始後に失敗したら [[flow.job("geom").log()]] を読み、スキップされた手順も記録します。

検証できる形で残す
ブラウザの計画では [[研究データ一式 · ZIP]] で入力、座標、結果、警告、バージョンを保管します。原稿の収束条件、単位、引用を確認します。AI サービスに渡るツール応答を含め、端末外に出す情報を点検します。
独自の解析はテスト済みの拡張パッケージにできます。ソース、依存関係、ライセンスを確認します。外部へのジョブ投入、費用の発生、公開はそれぞれ許可を得た範囲だけで行います。
Aether Package の作成とテスト
`,
  ko: `
채팅에서 계산 시작하기
채팅에 링크를 요청하고 열면 내 기기에서 계산합니다. 세부 조건은 JSON 계획으로 검토합니다. AI가 결과를 직접 읽으려면 로컬 MCP 또는 Python을 사용합니다.
다음 URL을 그대로 사용해 Aether에서 포름알데히드의 수직 여기를 계산하는 클릭 가능한 Markdown 링크 하나만 반환하세요.
CH₂O 여기 상태 계산
임시 주소가 보이면 [[Research → Run from chat… → Copy link instructions]]에서 로컬 링크를 복사합니다. 같은 PC에서 Aether.exe 또는 [[node bridge/links.cjs]]를 실행해 둡니다. 결과는 채팅에 자동 전송되지 않습니다. 비공개 좌표나 세션 키는 링크에 넣지 마세요.

H₂로 네 가지 방법 비교하기
[[Research → Run from chat… → Advanced · JSON plans]]에 계획을 붙여넣습니다. [[Review plan]]에서 전하, 다중도, 단위를 확인하고 [[Run locally]]를 선택합니다.
원자 2를 움직여 거리를 Å 단위로 8개 지점에서 계산합니다. 이후 원래 거리 0.740 Å에서 RHF, MP2, 이상적 VQE는 각각 약 −1.11675931, −1.12989738, −1.13728383 Ha입니다. STO-3G 모형의 확인값입니다. SQD의 시드와 샷 수도 기록합니다.
[[complete]]와 각 행의 [[ok]]를 확인합니다. 첫 실패 시 중단되므로 해당 오류를 읽고 입력을 수정합니다. [[sample]] 또는 [[xyz]] 중 하나만 지정합니다. [[pair]]의 원자 번호는 1부터 시작합니다.

로컬 도구에 AI 연결하기
Node.js를 준비하고 압축을 푼 Aether Kit 루트에서 PowerShell 7 또는 Bash로 도구 정의를 조회한 뒤 물 분자를 계산합니다.
MCP 명령을 [[node]]로 설정하고 [[bridge/aether.cjs]]의 절대 경로와 [[mcp]]를 순서대로 별도 인수로 전달합니다. 초기화 후 [[tools/list]]를 확인합니다. 다음은 같은 계산을 요청하는 [[tools/call]] 전문입니다.
[[energy]]는 약 −74.99851975 Ha입니다. [[isError]]를 먼저 확인합니다. [[structuredContent]]가 없으면 [[content[0].text]]를 JSON으로 읽습니다. 도구가 보이지 않으면 경로를 확인하고 클라이언트를 다시 시작합니다. 기본 서버는 화면과 독립적으로 동작합니다.

가장 강한 전이 찾기
Kit 루트에서 Python 3.9 이상과 Node.js로 CIS 단일항 전이 5개를 진동자 세기 순으로 정렬합니다.
이 구조의 S₁은 약 4.306 eV로 거의 어둡고 가장 강한 S₃는 12.373 eV, f ≈ 0.308입니다. 수직 여기는 구조와 기저에 따라 달라집니다. 실험 피크를 배정하기 전에 상태 특성과 더 큰 기저의 결과를 확인합니다.
[[AetherError]]가 발생하면 메시지를 읽고 시료명, 스핀, 기저 크기를 확인합니다. 모형 변경을 기록합니다.

Job Center와 작업 공유하기
같은 PC에서 PySCF를 활성화하고 Job Center를 엽니다. MCP는 비공개 환경 변수 [[AETHER_SESSION]]을 설정하고 [[mcp]] 뒤에 [[--project]]를 추가하면 [[aether_session]]에 [[{"op":"inspect"}]]를 전달할 수 있습니다. [[aether_research]]가 설치된 Python 3.10 이상에서는 프롬프트에 전용 URL을 입력합니다.
두 단계의 추정치와 허용 CPU, 메모리, 시간을 검토합니다. 승인된 경우 같은 Python 세션에서 한 번만 제출합니다. 진동수, 기울기, 스핀, SCF 안정성이 극소점 후보 조건을 만족할 때만 최적 구조에서 PBE0 단일점 계산을 진행합니다.
시간 초과 후에도 계산이 계속될 수 있습니다. 재시도 전에 [[p.jobs()]]와 [[flow.snapshot()]]을 확인합니다. 첫 작업이 시작 후 실패했다면 [[flow.job("geom").log()]]를 읽고 건너뛴 단계도 기록합니다.

검증 자료 보관하기
브라우저의 [[Download study · ZIP]]으로 입력, 좌표, 결과, 경고, 버전을 저장합니다. 원고의 수렴 조건, 단위, 인용을 확인합니다. AI 서비스가 받는 응답을 포함해 기기 밖으로 전송되는 정보를 검토합니다.
테스트한 패키지로 분석을 확장합니다. 소스, 의존성, 라이선스를 확인합니다. 외부 작업 제출, 비용 발생, 공개에는 각각 권한이 필요합니다.
Aether Package 만들기 및 테스트
`,
  zh: `
从聊天开始计算
让聊天助手生成链接，打开后即可在本机计算。要精确设定步骤，请审核 JSON 计划。若需 AI 直接读取结果，可连接本地 MCP 或使用 Python。
请原样使用以下网址，只返回一个可点击的 Markdown 链接，用 Aether 计算甲醛的垂直激发。
计算 CH₂O 的激发态
如果网址中仍有占位符，请从 [[Research → Run from chat… → Copy link instructions]] 复制本地链接，并在同一台电脑上保持 Aether.exe 或 [[node bridge/links.cjs]] 运行。结果不会自动发送到聊天。切勿将保密坐标或会话密钥放入链接。

用 H₂ 比较四种方法
在 [[Research → Run from chat… → Advanced · JSON plans]] 中粘贴计划。在 [[Review plan]] 中检查电荷、多重度和单位，然后选择 [[Run locally]]。
移动第 2 个原子，按 Å 扫描 8 个距离。其余步骤使用原始距离 0.740 Å。RHF、MP2 和理想 VQE 的参考值依次约为 −1.11675931、−1.12989738 和 −1.13728383 Ha。这仅检验 STO-3G 模型。请记录 SQD 的随机种子与采样次数。
检查 [[complete]] 和各行的 [[ok]]。首个失败步骤会使执行停止。读取该行错误，修正输入后再运行。[[sample]] 和 [[xyz]] 只能选一个。[[pair]] 中原子编号从 1 开始。

将 AI 连接到本地工具
安装 Node.js 后，在解压的 Aether Kit 根目录用 PowerShell 7 或 Bash 查看参数定义，再计算水分子。
MCP 命令为 [[node]]，依次传入 [[bridge/aether.cjs]] 的绝对路径和 [[mcp]] 两个独立参数。初始化后查询 [[tools/list]]。下面是执行同一计算的完整 [[tools/call]] 请求。
[[energy]] 应约为 −74.99851975 Ha。先检查 [[isError]]，读取 [[structuredContent]]。如果缺少该字段，则将 [[content[0].text]] 解析为 JSON。找不到工具时，检查路径并重启客户端。默认服务器独立于界面运行。

找出最强跃迁
在 Kit 根目录用 Python 3.9 以上版本和 Node.js 计算五个 CIS 单重态跃迁，按振子强度排序。
该结构的 S₁ 约为 4.306 eV，几乎是暗态。五者中最强的是 S₃，约为 12.373 eV，f ≈ 0.308。垂直激发取决于结构和基组。对实验峰归属前，请核实态的性质并用更大基组比较。
若收到 [[AetherError]]，请阅读提示，检查样本名称、自旋和基组大小。记录所有模型变更。

与 Job Center 共享工作流
在同一台电脑上启用 PySCF 并打开 Job Center。为 MCP 私密设置 [[AETHER_SESSION]] 环境变量，在 [[mcp]] 后追加 [[--project]]，即可向 [[aether_session]] 发送 [[{"op":"inspect"}]]。以下示例需 Python 3.10 以上和 [[aether_research]]，按提示输入专用网址。
检查两步的估算和获准使用的 CPU、内存及时间。获授权后在同一 Python 会话中提交一次。仅当频率、梯度、自旋和 SCF 稳定性符合候选极小点条件时，才在优化后的结构上执行 PBE0 单点计算。
超时后计算可能仍在继续。重试前检查 [[p.jobs()]] 和 [[flow.snapshot()]]。若首个任务启动后失败，查看 [[flow.job("geom").log()]]，并记录跳过的步骤。

保存验证依据
在浏览器中用 [[Download study · ZIP]] 保存输入、坐标、结果、警告和版本。核对初稿中的收敛条件、单位及引用。检查所有传出本机的数据，包括发往 AI 服务的工具响应。
使用经过测试的扩展包增加分析功能。检查源码、依赖和许可证。提交外部任务、产生费用和公开发布均需分别获得授权。
创建并测试 Aether Package
`,
  'zh-TW': `
從聊天開始計算
請聊天助手產生連結，開啟後即可在本機計算。要自訂步驟，請審閱 JSON 計畫。若需 AI 直接讀取結果，可連接本機 MCP 或使用 Python。
請原樣使用以下網址，只回覆一個可點擊的 Markdown 連結，以 Aether 計算甲醛的垂直激發。
計算 CH₂O 的激發態
如果網址中仍有預留文字，請從 [[Research → Run from chat… → Copy link instructions]] 複製本機連結，並在同一台電腦上保持 Aether.exe 或 [[node bridge/links.cjs]] 執行。結果不會自動傳回聊天。切勿將機密座標或工作階段金鑰放入連結。

以 H₂ 比較四種方法
將計畫貼至 [[Research → Run from chat… → Advanced · JSON plans]]。在 [[Review plan]] 檢查電荷、多重度和單位，再選擇 [[Run locally]]。
移動第 2 個原子，以 Å 為單位掃描 8 個距離。其餘步驟使用原始距離 0.740 Å。RHF、MP2 和理想 VQE 的參考值依序約為 −1.11675931、−1.12989738 和 −1.13728383 Ha。這僅檢驗 STO-3G 模型。請記錄 SQD 的亂數種子與取樣次數。
檢查 [[complete]] 和各列的 [[ok]]。執行會在第一個失敗步驟停止。閱讀錯誤訊息，修正輸入再執行。[[sample]] 和 [[xyz]] 只能擇一。[[pair]] 的原子編號從 1 開始。

將 AI 連接至本機工具
安裝 Node.js 後，在解壓縮的 Aether Kit 根目錄透過 PowerShell 7 或 Bash 查看參數定義，再計算水分子。
MCP 指令為 [[node]]，依序傳入 [[bridge/aether.cjs]] 的絕對路徑和 [[mcp]] 兩個獨立引數。初始化後查詢 [[tools/list]]。以下是執行同一計算的完整 [[tools/call]] 請求。
[[energy]] 應約為 −74.99851975 Ha。先檢查 [[isError]]，讀取 [[structuredContent]]。若無此欄位，則將 [[content[0].text]] 解析為 JSON。找不到工具時，檢查路徑並重新啟動用戶端。預設伺服器可獨立於介面運作。

找出最強躍遷
在 Kit 根目錄用 Python 3.9 以上版本與 Node.js 計算五個 CIS 單重態躍遷，依振子強度排序。
此結構的 S₁ 約為 4.306 eV，幾乎是暗態。五者中最強的是 S₃，約為 12.373 eV，f ≈ 0.308。垂直激發取決於結構和基組。指認實驗峰前，請確認激發態的性質並以更大的基組比較。
若收到 [[AetherError]]，請閱讀訊息，檢查樣本名稱、自旋和基組大小。記錄所有模型變更。

與 Job Center 共用工作流程
在同一台電腦上啟用 PySCF 並開啟 Job Center。私下為 MCP 設定環境變數 [[AETHER_SESSION]]，在 [[mcp]] 後加上 [[--project]]，即可向 [[aether_session]] 傳送 [[{"op":"inspect"}]]。以下範例需 Python 3.10 以上和 [[aether_research]]，請依提示輸入專用網址。
檢查兩步的估算和獲准使用的 CPU、記憶體及時間。取得授權後，在同一個 Python 工作階段提交一次。僅當頻率、梯度、自旋和 SCF 穩定性符合候選極小點條件時，才以最佳化後的結構執行 PBE0 單點計算。
逾時後計算可能仍在執行。重試前檢查 [[p.jobs()]] 和 [[flow.snapshot()]]。若首個工作啟動後失敗，查看 [[flow.job("geom").log()]]，並記錄略過的步驟。

保存驗證依據
在瀏覽器中以 [[Download study · ZIP]] 保存輸入、座標、結果、警告和版本。核對初稿中的收斂條件、單位及引用。檢查所有傳出本機的資料，包括傳給 AI 服務的工具回應。
使用經過測試的套件擴充分析功能。檢查原始碼、相依項目和授權條款。提交外部工作、產生費用及公開發佈均需分別取得授權。
建立並測試 Aether Package
`,
  de: `
Eine Rechnung im Chat vorbereiten
Lassen Sie sich im Chat einen Link erstellen. Wenn Sie ihn öffnen, rechnet Aether auf Ihrem Gerät. Für eigene Abläufe prüfen Sie einen JSON-Plan. Für direkten Zugriff auf Ergebnisse verwenden Sie einen lokalen MCP-Client oder Python.
Gib mir einen einzigen anklickbaren Markdown-Link zur Berechnung vertikaler Anregungen von Formaldehyd in Aether. Verwende genau diese URL.
Anregungen von CH₂O berechnen
Falls die Adresse einen Platzhalter enthält, kopieren Sie den lokalen Link über [[Research → Run from chat… → Copy link instructions]]. Lassen Sie Aether.exe oder [[node bridge/links.cjs]] auf diesem PC laufen. Aether schickt keine Ergebnisse automatisch an den Chat. Vertrauliche Koordinaten und Sitzungsschlüssel gehören in keinen Link.

Vier Methoden mit H₂ vergleichen
Fügen Sie den Plan unter [[Research → Run from chat… → Advanced · JSON plans]] ein. Prüfen Sie Ladung, Multiplizität und Einheiten unter [[Review plan]]. Wählen Sie dann [[Run locally]].
Beim Scan wird Atom 2 verschoben, um acht Abstände in Å zu untersuchen. Für die weiteren Schritte gilt wieder der ursprüngliche Abstand von 0,740 Å. RHF, MP2 und ideales VQE ergeben ungefähr −1,11675931, −1,12989738 und −1,13728383 Ha. Diese Werte prüfen das STO-3G-Modell. Halten Sie für SQD Startwert und Anzahl der Messungen fest.
Prüfen Sie [[complete]] und in jeder Zeile [[ok]]. Die Ausführung endet beim ersten Fehler. Korrigieren Sie die betroffene Eingabe vor einem neuen Versuch. Geben Sie entweder [[sample]] oder [[xyz]] an. Die Atomnummern in [[pair]] beginnen bei 1.

Lokale Werkzeuge mit einem Agenten verbinden
Öffnen Sie PowerShell 7 oder Bash im Stammverzeichnis des entpackten Aether Kit mit installiertem Node.js. Rufen Sie die Parameterschemata ab und testen Sie Wasser.
Setzen Sie im MCP-Client den Befehl auf [[node]]. Übergeben Sie den absoluten Pfad zu [[bridge/aether.cjs]] und danach [[mcp]] als getrennte Argumente. Prüfen Sie nach der Initialisierung [[tools/list]]. So sieht die vollständige [[tools/call]]-Anfrage für dieselbe Rechnung aus.
[[energy]] sollte etwa −74,99851975 Ha betragen. Prüfen Sie zuerst [[isError]]. Lesen Sie [[structuredContent]] oder, falls es fehlt, dekodieren Sie [[content[0].text]] als JSON. Fehlt das Werkzeug, prüfen Sie den Pfad und starten Sie den Client neu. Der Standardserver läuft unabhängig von der Oberfläche.

Den stärksten Übergang finden
Mit Python ab 3.9 und Node.js im Kit-Stammverzeichnis sortiert dieses Skript fünf CIS-Singulettübergänge nach der Oszillatorstärke.
Bei dieser Geometrie liegt S₁ bei etwa 4,306 eV und ist fast dunkel. Von den fünf Übergängen ist S₃ bei 12,373 eV mit f ≈ 0,308 am stärksten. Die vertikalen Anregungen hängen von Geometrie und Basissatz ab. Prüfen Sie den Zustandscharakter und vergleichen Sie mit einem größeren Basissatz, bevor Sie eine experimentelle Bande zuordnen.
Lesen Sie bei [[AetherError]] die Meldung und prüfen Sie Probennamen, Spin und Basisgröße. Dokumentieren Sie Änderungen am Modell.

Abläufe mit dem Job Center teilen
Starten Sie das Job Center mit PySCF auf demselben PC. Setzen Sie im MCP-Client [[AETHER_SESSION]] vertraulich und ergänzen Sie [[--project]] nach [[mcp]]. Rufen Sie [[aether_session]] mit [[{"op":"inspect"}]] auf. In Python ab 3.10 mit [[aether_research]] geben Sie die private URL bei der Abfrage ein.
Prüfen Sie beide Schätzungen und die Freigaben für CPU, Speicher und Laufzeit. Senden Sie den Auftrag nach Freigabe einmal in derselben Python-Sitzung ab. Nur wenn Frequenzen, Gradient, Spin und SCF-Stabilität für ein mögliches Minimum sprechen, folgt die PBE0-Einzelpunktrechnung an der optimierten Struktur.
Nach einer Zeitüberschreitung kann die Rechnung weiterlaufen. Prüfen Sie vor einem neuen Versuch [[p.jobs()]] und [[flow.snapshot()]]. Scheitert der erste Auftrag nach dem Start, lesen Sie [[flow.job("geom").log()]]. Halten Sie übersprungene Schritte fest.

Nachweise sichern
Sichern Sie mit [[Download study · ZIP]] im Browser Eingaben, Koordinaten, Ergebnisse, Warnungen und Version. Prüfen Sie Konvergenz, Einheiten und Quellen im Entwurf. Kontrollieren Sie Daten, die das Gerät verlassen, einschließlich der Antworten an KI-Dienste.
Erweitern Sie die Analyse mit einem getesteten Paket. Prüfen Sie Quellcode, Abhängigkeiten und Lizenz. Externe Aufträge, Kosten und Veröffentlichungen benötigen jeweils eine Freigabe.
Ein Aether Package erstellen und testen
`,
  fr: `
Lancer un calcul depuis une conversation
Demandez à l’assistant de préparer un lien. Ouvrez-le pour lancer le calcul sur votre appareil. Pour personnaliser les étapes, vérifiez un plan JSON. Pour donner à un agent un accès direct aux résultats, utilisez MCP en local ou Python.
Renvoie un seul lien Markdown cliquable pour calculer les excitations verticales du formaldéhyde dans Aether. Reprends exactement cette URL.
Calculer les excitations de CH₂O
Si l’adresse est provisoire, copiez le lien local via [[Research → Run from chat… → Copy link instructions]]. Laissez Aether.exe ou [[node bridge/links.cjs]] en marche sur ce PC. Aether ne transmet pas les résultats au chat automatiquement. Évitez toute coordonnée confidentielle ou clé de session dans un lien.

Comparer quatre méthodes sur H₂
Collez le plan dans [[Research → Run from chat… → Advanced · JSON plans]]. Vérifiez la charge, la multiplicité et les unités avec [[Review plan]], puis choisissez [[Run locally]].
Le balayage déplace l’atome 2 sur huit distances en Å. Les étapes suivantes utilisent la distance initiale de 0,740 Å. Pour RHF, MP2 et VQE idéal, attendez-vous à environ −1,11675931, −1,12989738 et −1,13728383 Ha. Ce test porte sur le modèle STO-3G. Notez la graine aléatoire et le nombre de mesures pour SQD.
Vérifiez [[complete]] et le champ [[ok]] de chaque ligne. Le calcul s’arrête au premier échec. Lisez le message et corrigez la saisie avant de recommencer. Choisissez soit [[sample]], soit [[xyz]]. Dans [[pair]], les indices commencent à 1.

Connecter un agent aux outils locaux
Avec Node.js installé, ouvrez PowerShell 7 ou Bash à la racine du Kit Aether décompressé. Consultez les schémas des paramètres et faites un essai sur l’eau.
Dans le client MCP, choisissez [[node]] comme commande. Passez le chemin absolu de [[bridge/aether.cjs]], puis [[mcp]], en deux arguments distincts. Après initialisation, consultez [[tools/list]]. Voici la requête [[tools/call]] complète pour le même calcul.
Le champ [[energy]] doit valoir environ −74,99851975 Ha. Vérifiez d’abord [[isError]]. Lisez [[structuredContent]] ou, à défaut, décodez [[content[0].text]] en JSON. Si l’outil manque, vérifiez le chemin et relancez le client. Le serveur par défaut fonctionne indépendamment de l’interface.

Repérer la transition la plus intense
À la racine du Kit, utilisez Python 3.9 ou supérieur avec Node.js. Ce script classe cinq transitions singulets CIS par force d’oscillateur.
Pour cette géométrie, la transition vers S₁, à environ 4,306 eV, est presque interdite. La plus intense des cinq mène à S₃ à 12,373 eV, avec f ≈ 0,308. Les excitations verticales dépendent de la géométrie et de la base. Avant d’attribuer un pic expérimental, vérifiez la nature des états et comparez avec une base plus étendue.
En cas d’[[AetherError]], lisez le message et vérifiez le nom de l’échantillon, le spin et la taille de la base. Consignez les changements de modèle.

Partager une procédure avec Job Center
Ouvrez Job Center avec PySCF sur ce même PC. Dans le client MCP, définissez [[AETHER_SESSION]] en privé, ajoutez [[--project]] après [[mcp]] et appelez [[aether_session]] avec [[{"op":"inspect"}]]. Sous Python 3.10 ou supérieur avec [[aether_research]], entrez l’URL privée à l’invite.
Vérifiez les deux estimations et les limites autorisées de CPU, mémoire et temps. Après autorisation, soumettez une seule fois dans la même session Python. Le calcul ponctuel PBE0 utilise la géométrie optimisée uniquement si les fréquences, le gradient, le spin et la stabilité SCF indiquent un minimum possible.
Un dépassement du délai peut laisser le calcul actif. Vérifiez [[p.jobs()]] et [[flow.snapshot()]] avant de relancer. Si le premier calcul échoue après le démarrage, consultez [[flow.job("geom").log()]]. Notez les étapes ignorées.

Conserver les éléments de vérification
Dans le navigateur, utilisez [[Download study · ZIP]] pour archiver les entrées, les coordonnées, les résultats, les avertissements et la version. Vérifiez convergence, unités et citations du brouillon. Examinez les données qui quittent l’appareil, y compris les réponses transmises au service d’IA.
Pour enrichir l’analyse, choisissez un paquet testé. Vérifiez son code, ses dépendances et sa licence. Les soumissions externes, les frais et la publication nécessitent chacun une autorisation.
Créer et tester un Aether Package
`,
  es: `
Iniciar un cálculo desde el chat
Pide al asistente que prepare un enlace. Al abrirlo, Aether calcula en tu dispositivo. Para personalizar los pasos, revisa un plan JSON. Para que el agente lea los resultados directamente, usa MCP en local o Python.
Devuelve un único enlace de Markdown en el que pueda hacer clic para calcular las excitaciones verticales del formaldehído en Aether. Usa exactamente esta URL.
Calcular excitaciones de CH₂O
Si aparece un marcador en la dirección, copia el enlace local desde [[Research → Run from chat… → Copy link instructions]]. Mantén Aether.exe o [[node bridge/links.cjs]] en ejecución en el mismo equipo. Los resultados no se envían automáticamente al chat. Evita incluir coordenadas privadas o claves de sesión en enlaces.

Comparar cuatro métodos para H₂
Pega este plan en [[Research → Run from chat… → Advanced · JSON plans]]. Comprueba la carga, la multiplicidad y las unidades con [[Review plan]] y selecciona [[Run locally]].
El barrido mueve el átomo 2 para estudiar ocho distancias en Å. Los demás pasos usan la distancia inicial de 0,740 Å. Los valores de referencia para RHF, MP2 y VQE ideal son aproximadamente −1,11675931, −1,12989738 y −1,13728383 Ha. Esta prueba evalúa el modelo STO-3G. Registra la semilla y el número de mediciones de SQD.
Consulta [[complete]] y el campo [[ok]] de cada fila. La ejecución se detiene en el primer fallo. Lee el error y corrige la entrada antes de repetirla. Elige entre [[sample]] y [[xyz]]. En [[pair]], los átomos se numeran desde 1.

Conectar un agente a herramientas locales
Con Node.js instalado, abre PowerShell 7 o Bash en la raíz del Kit de Aether descomprimido. Consulta los esquemas de los parámetros y prueba el cálculo del agua.
Configura el comando [[node]] en el cliente MCP. Pasa la ruta absoluta de [[bridge/aether.cjs]] y luego [[mcp]] como argumentos separados. Tras la inicialización, consulta [[tools/list]]. Esta es la solicitud [[tools/call]] completa para el mismo cálculo.
El campo [[energy]] debería rondar −74,99851975 Ha. Comprueba primero [[isError]]. Lee [[structuredContent]] o, si falta, interpreta [[content[0].text]] como JSON. Si no aparece la herramienta, comprueba la ruta y reinicia el cliente. El servidor predeterminado funciona de forma independiente de la interfaz.

Encontrar la transición más intensa
Usa Python 3.9 o posterior y Node.js en la raíz del Kit. Este código ordena cinco transiciones singlete de CIS por su fuerza de oscilador.
Para esta geometría, S₁ está cerca de 4,306 eV y apenas absorbe. La más intensa de las cinco es S₃ a 12,373 eV con f ≈ 0,308. Las excitaciones verticales dependen de la geometría y la base. Revisa el carácter de los estados y compara con una base mayor antes de asignar un pico experimental.
Si aparece [[AetherError]], lee el mensaje y revisa el nombre de la muestra, el espín y el tamaño de la base. Documenta cualquier cambio del modelo.

Compartir un flujo de trabajo con Job Center
Abre Job Center con PySCF en el mismo equipo. En MCP, define [[AETHER_SESSION]] en privado, añade [[--project]] después de [[mcp]] y llama a [[aether_session]] con [[{"op":"inspect"}]]. Con Python 3.10 o posterior y [[aether_research]], introduce la URL privada cuando se solicite.
Revisa las dos estimaciones y los límites de CPU, memoria y tiempo autorizados. Con permiso, envía el flujo una sola vez en la misma sesión de Python. El cálculo de punto único PBE0 usa la estructura optimizada solo si las frecuencias, el gradiente, el espín y la estabilidad SCF indican un posible mínimo.
Si se agota el tiempo de espera, el cálculo puede seguir activo. Consulta [[p.jobs()]] y [[flow.snapshot()]] antes de repetirlo. Si el primer trabajo falla tras iniciarse, consulta [[flow.job("geom").log()]]. Anota los pasos omitidos.

Conservar los datos de verificación
En el navegador, utiliza [[Download study · ZIP]] para guardar las entradas, coordenadas, resultados, avisos y versión. Revisa la convergencia, las unidades y las citas del borrador. Comprueba qué datos salen del equipo, incluidas las respuestas que recibe el servicio de IA.
Amplía el análisis con un paquete probado. Revisa el código, las dependencias y la licencia. El envío externo, los gastos y la publicación requieren autorizaciones por separado.
Crear y probar un Aether Package
`,
  ar: `
بدء الحساب من المحادثة
اطلب من المساعد إعداد رابط، ثم افتحه لتشغيل الحساب على جهازك. لتخصيص الخطوات راجع خطة JSON. ولتمكين المساعد من قراءة النتائج مباشرة استخدم MCP محليًا أو Python.
أعد رابط Markdown واحدًا قابلًا للنقر لحساب الإثارات الرأسية للفورمالديهايد في Aether. استخدم هذا العنوان كما هو.
حساب حالات الإثارة في CH₂O
إذا كان العنوان مؤقتًا، فانسخ الرابط المحلي من [[Research → Run from chat… → Copy link instructions]]. أبقِ Aether.exe أو [[node bridge/links.cjs]] قيد التشغيل على الجهاز نفسه. لا تُرسَل النتائج تلقائيًا إلى المحادثة. تجنب وضع الإحداثيات السرية أو مفاتيح الجلسات في الروابط.

مقارنة أربع طرق لجزيء H₂
ألصق الخطة في [[Research → Run from chat… → Advanced · JSON plans]]. تحقق من الشحنة والتعددية المغزلية والوحدات عبر [[Review plan]] ثم اختر [[Run locally]].
يحرّك المسح الذرة الثانية لدراسة ثماني مسافات بالأنغستروم. تستخدم الخطوات الباقية المسافة الأصلية [[0.740 Å]]. القيم التقريبية لكل من RHF وMP2 وVQE المثالي على الترتيب هي [[−1.11675931]] و[[−1.12989738]] و[[−1.13728383 Ha]]. يختبر ذلك نموذج STO-3G. سجّل البذرة العشوائية وعدد القياسات في SQD.
تحقق من [[complete]] ومن [[ok]] في كل صف. يتوقف التنفيذ عند أول إخفاق. اقرأ رسالة الخطأ وصحح المدخلات قبل إعادة المحاولة. اختر إما [[sample]] أو [[xyz]]. يبدأ ترقيم الذرات في [[pair]] من 1.

ربط المساعد بالأدوات المحلية
بعد تثبيت Node.js، افتح PowerShell 7 أو Bash في المجلد الرئيسي لحزمة Aether Kit بعد فك الضغط. اعرض تعريفات المعاملات ثم اختبر الحساب لجزيء الماء.
اضبط أمر عميل MCP على [[node]]، ومرر المسار المطلق إلى [[bridge/aether.cjs]] ثم [[mcp]] كوسيطين منفصلين. بعد التهيئة راجع [[tools/list]]. هذا طلب [[tools/call]] كامل للحساب نفسه.
القيمة المتوقعة للحقل [[energy]] تقارب [[−74.99851975 Ha]]. افحص [[isError]] أولًا. اقرأ [[structuredContent]]، وإذا غاب فحلّل [[content[0].text]] بصيغة JSON. إذا لم تجد الأداة، فتحقق من المسار وأعد تشغيل العميل. يعمل الخادم الافتراضي باستقلال عن الواجهة.

تحديد أقوى انتقال
استخدم Python 3.9 أو أحدث وNode.js من المجلد الرئيسي للحزمة. يرتب هذا البرنامج خمسة انتقالات أحادية من حساب CIS حسب قوة المذبذب.
لهذه البنية يقع S₁ قرب [[4.306 eV]] وشدته شبه معدومة. أقوى الانتقالات الخمسة هو S₃ عند [[12.373 eV]] بقوة [[f ≈ 0.308]]. تعتمد الإثارات الرأسية على البنية ومجموعة الأساس. تحقق من طبيعة الحالات وقارن بمجموعة أساس أكبر قبل إسناد قمة تجريبية.
إذا ظهر [[AetherError]]، فاقرأ الرسالة وتحقق من اسم العينة واللف المغزلي وحجم مجموعة الأساس. وثّق أي تغيير في النموذج.

مشاركة سير العمل مع Job Center
شغّل Job Center مع PySCF على الجهاز نفسه. اضبط [[AETHER_SESSION]] بسرية في بيئة عميل MCP وأضف [[--project]] بعد [[mcp]] ثم استدعِ [[aether_session]] بالمعامل [[{"op":"inspect"}]]. في Python 3.10 أو أحدث مع تثبيت [[aether_research]]، أدخل عنوان الجلسة الخاص عند الطلب.
راجع تقديرات المرحلتين وحدود المعالج والذاكرة والوقت المسموح بها. بعد الحصول على الإذن أرسل المهمة مرة واحدة في جلسة Python نفسها. يجري حساب النقطة الواحدة بطريقة PBE0 على البنية المحسّنة فقط إذا أشارت الترددات والتدرج واللف المغزلي واستقرار SCF إلى حد أدنى محتمل.
قد يستمر الحساب بعد انتهاء مهلة الانتظار. افحص [[p.jobs()]] و[[flow.snapshot()]] قبل إعادة المحاولة. إذا أخفقت المهمة الأولى بعد البدء فراجع [[flow.job("geom").log()]]. سجّل الخطوات التي جرى تخطيها.

حفظ أدلة التحقق
استخدم [[Download study · ZIP]] في المتصفح لحفظ المدخلات والإحداثيات والنتائج والتحذيرات والإصدار. راجع التقارب والوحدات والمراجع في المسودة. افحص البيانات التي تغادر الجهاز بما فيها ردود الأدوات المرسلة إلى خدمة الذكاء الاصطناعي.
وسّع التحليل بحزمة مختبرة. راجع الشفرة والاعتماديات والترخيص. يتطلب إرسال المهام الخارجية وتحمل التكاليف والنشر إذنًا لكل منها.
إنشاء حزمة Aether واختبارها
`,
  hi: `
चैट से गणना शुरू करें
चैट से लिंक बनवाएँ और उसे खोलें। गणना आपके डिवाइस पर होगी। अपने हिसाब से चरण तय करने के लिए JSON योजना की जाँच करें। अगर एजेंट को सीधे परिणाम पढ़ने हैं, तो स्थानीय MCP या Python का उपयोग करें।
Aether में फ़ॉर्मैल्डिहाइड के ऊर्ध्वाधर उत्तेजन की गणना के लिए केवल एक क्लिक करने योग्य Markdown लिंक दें। इस URL का ज्यों का त्यों उपयोग करें।
CH₂O की उत्तेजित अवस्थाओं की गणना करें
अगर पते में अस्थायी पाठ दिखता है, तो [[Research → Run from chat… → Copy link instructions]] से स्थानीय लिंक लें। उसी कंप्यूटर पर Aether.exe या [[node bridge/links.cjs]] चालू रखें। परिणाम अपने आप चैट में नहीं भेजे जाते। लिंक में गोपनीय निर्देशांक या सेशन की कुंजी न रखें।

H₂ पर चार विधियों की तुलना करें
[[Research → Run from chat… → Advanced · JSON plans]] में यह योजना पेस्ट करें। [[Review plan]] में आवेश, स्पिन बहुलता और इकाइयाँ जाँचें। फिर [[Run locally]] चुनें।
स्कैन में दूसरे परमाणु को खिसकाकर आठ दूरियों पर Å में गणना होती है। अगले चरणों में मूल दूरी 0.740 Å रहती है। RHF, MP2 और आदर्श VQE के मान क्रमशः लगभग −1.11675931, −1.12989738 और −1.13728383 Ha हैं। इससे STO-3G मॉडल की जाँच होती है। SQD के लिए रैंडम सीड और मापों की संख्या दर्ज करें।
[[complete]] और हर पंक्ति का [[ok]] जाँचें। पहली विफलता पर गणना रुक जाती है। त्रुटि पढ़ें और फिर से चलाने से पहले इनपुट सुधारें। [[sample]] या [[xyz]] में से एक चुनें। [[pair]] में परमाणुओं की गिनती 1 से शुरू होती है।

एजेंट को स्थानीय टूल से जोड़ें
Node.js इंस्टॉल करने के बाद, निकाले गए Aether Kit के मुख्य फ़ोल्डर में PowerShell 7 या Bash खोलें। पहले पैरामीटर की परिभाषाएँ देखें, फिर पानी पर गणना आज़माएँ।
MCP क्लाइंट में कमांड [[node]] रखें। [[bridge/aether.cjs]] का पूरा पथ और फिर [[mcp]] अलग-अलग आर्गुमेंट के रूप में दें। कनेक्शन शुरू होने पर [[tools/list]] देखें। उसी गणना के लिए पूरा [[tools/call]] अनुरोध नीचे है।
[[energy]] लगभग −74.99851975 Ha होनी चाहिए। पहले [[isError]] जाँचें। [[structuredContent]] पढ़ें। उसके अभाव में [[content[0].text]] को JSON के रूप में पढ़ें। टूल न मिले तो पथ जाँचकर क्लाइंट फिर से शुरू करें। डिफ़ॉल्ट सर्वर स्क्रीन से स्वतंत्र चलता है।

सबसे प्रबल संक्रमण ढूँढ़ें
Kit के मुख्य फ़ोल्डर में Python 3.9 या बाद का संस्करण और Node.js इस्तेमाल करें। यह स्क्रिप्ट पाँच CIS सिंगलेट संक्रमणों को दोलक शक्ति के क्रम में रखती है।
इस संरचना में S₁ लगभग 4.306 eV पर है और इसकी तीव्रता लगभग शून्य है। पाँचों में सबसे प्रबल S₃ है, जिसकी ऊर्जा 12.373 eV और f ≈ 0.308 है। ऊर्ध्वाधर उत्तेजन संरचना और आधार समुच्चय पर निर्भर करते हैं। प्रयोग में मिले शिखर की पहचान से पहले अवस्थाओं के गुण जाँचें और बड़े आधार समुच्चय से तुलना करें।
[[AetherError]] मिलने पर संदेश पढ़ें और नमूने का नाम, स्पिन तथा आधार का आकार जाँचें। मॉडल के हर बदलाव को दर्ज करें।

Job Center के साथ कार्यप्रवाह साझा करें
उसी कंप्यूटर पर PySCF सक्रिय करके Job Center खोलें। MCP क्लाइंट के निजी परिवेश में [[AETHER_SESSION]] सेट करें। [[mcp]] के बाद [[--project]] जोड़ें और [[aether_session]] को [[{"op":"inspect"}]] के साथ बुलाएँ। Python 3.10 या बाद के संस्करण में [[aether_research]] इंस्टॉल हो तो पूछे जाने पर निजी URL दर्ज करें।
दोनों चरणों के अनुमान और CPU, मेमोरी व समय की स्वीकृत सीमाएँ जाँचें। अनुमति मिलने पर उसी Python सेशन से एक बार काम भेजें। आवृत्तियाँ, प्रवणता, स्पिन और SCF स्थिरता संभावित न्यूनतम का संकेत दें, तभी अनुकूलित संरचना पर PBE0 की एकल बिंदु गणना होती है।
समय सीमा पूरी होने के बाद भी गणना चल सकती है। दोबारा भेजने से पहले [[p.jobs()]] और [[flow.snapshot()]] देखें। पहला काम शुरू होकर विफल हो तो [[flow.job("geom").log()]] पढ़ें। छूटे हुए चरण भी दर्ज करें।

सत्यापन के लिए रिकॉर्ड रखें
ब्राउज़र में [[Download study · ZIP]] से इनपुट, निर्देशांक, परिणाम, चेतावनियाँ और संस्करण सहेजें। मसौदे में अभिसरण, इकाइयाँ और संदर्भ जाँचें। AI सेवा को जाने वाले टूल के उत्तरों सहित डिवाइस से बाहर भेजी जाने वाली जानकारी की समीक्षा करें।
परीक्षित पैकेज से विश्लेषण का विस्तार करें। सोर्स कोड, निर्भरताएँ और लाइसेंस जाँचें। बाहरी काम भेजने, खर्च और प्रकाशन के लिए अलग-अलग अनुमति आवश्यक है।
Aether Package बनाएँ और जाँचें
`
};
