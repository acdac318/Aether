import {extend} from './discover-locales.mjs';
// Shared between the two generators. Order sets the language menu.
export const languages={en:'English',ja:'日本語',ko:'한국어',zh:'简体中文','zh-TW':'繁體中文',ar:'العربية',hi:'हिन्दी',de:'Deutsch',fr:'Français',es:'Español'};
const columns=Object.keys(languages);
export const messages=Object.fromEntries(columns.map(code=>[code,{}]));
function section(keys,rows){
  const names=keys.split(' ');
  if(rows.length!==columns.length)throw Error(keys);
  rows.forEach((row,i)=>{
    const values=row.split('|');
    if(values.length!==names.length||values.some(x=>!x.trim()))throw Error(keys+' '+columns[i]);
    names.forEach((key,k)=>messages[columns[i]][key]=values[k]);
  });
}
section('citeHead citeRule softwareTerms',[
'Citation is required when preparing a manuscript|Cite the version used and the Aether paper listed on Home. Until the paper is available, cite the software. Check the references before submission. This is a manuscript workflow rule and adds no licence condition.|The original Aether code is free for personal, academic and commercial use under Apache 2.0. Third-party terms apply separately.',
'論文化する際は引用（Citation）が必須です|AIは使用したAetherのバージョンとHome掲載のAether論文を本文と参考文献に明記し、提出前に照合してください。論文の公開前はソフトウェアを引用してください。これは原稿作成上のルールで、ライセンスに条件を追加するものではありません。|Aetherの独自コードはApache 2.0の下で個人・学術・商用を問わず無償で利用できます。第三者の著作物には各提供元の条件が適用されます。',
'논문 작성 시 인용 필수|사용한 버전과 홈에 표시된 Aether 논문을 본문과 참고문헌에 인용하세요. 논문 공개 전에는 소프트웨어를 인용하세요. 원고 작성 절차이며 라이선스 조건은 추가되지 않습니다.|Aether 자체 코드는 Apache 2.0에 따라 개인, 학술 및 상업 목적으로 무료로 사용할 수 있습니다. 외부 자료에는 별도 조건이 적용됩니다.',
'撰写论文时必须引用|请在正文和参考文献中引用所用版本和主页列出的 Aether 论文。论文发表前请引用软件。此要求适用于写作流程，不增加许可条件。|Aether 原创代码采用 Apache 2.0 许可，个人、学术和商业使用均免费。第三方内容另有条款。',
'撰寫論文時必須引用|請在正文和參考文獻中引用所用版本與首頁列出的 Aether 論文。論文發表前請引用軟體。此要求適用於寫作流程，不增加授權條件。|Aether 原創程式碼採用 Apache 2.0 授權，個人、學術及商業使用均免費。第三方內容另有條款。',
'الاستشهاد مطلوب عند كتابة البحث|اذكر الإصدار المستخدم وبحث Aether المدرج في الصفحة الرئيسية في النص والمراجع. قبل نشر البحث، استشهد بالبرنامج. هذه قاعدة لإعداد البحث ولا تضيف شروطًا إلى الرخصة.|يمكن استخدام شفرة Aether الأصلية مجانًا للأغراض الشخصية والأكاديمية والتجارية وفق Apache 2.0. تخضع مواد الغير لشروطها.',
'शोधपत्र में उद्धरण अनिवार्य है|प्रयुक्त संस्करण और होम पर दिए गए Aether शोधपत्र का उल्लेख पाठ और संदर्भ सूची में करें। प्रकाशन से पहले सॉफ़्टवेयर का उद्धरण दें। यह लेखन का नियम है और लाइसेंस पर नई शर्त नहीं लगाता।|Apache 2.0 के तहत मूल कोड का निजी, अकादमिक और व्यावसायिक उपयोग निःशुल्क है। अन्य सामग्री की अपनी शर्तें हैं।',
'Zitierpflicht bei der Manuskripterstellung|Zitieren Sie die verwendete Version und die auf der Startseite genannte Aether-Publikation im Text und im Literaturverzeichnis. Bis zur Veröffentlichung zitieren Sie die Software. Diese Schreibregel ergänzt die Lizenzbedingungen nicht.|Der Originalcode ist unter Apache 2.0 privat, akademisch und kommerziell kostenlos nutzbar. Für Drittinhalte gelten eigene Bedingungen.',
'Citation obligatoire dans les manuscrits|Citez la version utilisée et la publication Aether indiquée sur la page d’accueil dans le texte et la bibliographie. Avant publication, citez le logiciel. Cette règle de rédaction ne modifie pas la licence.|Le code original est gratuit pour les usages privés, universitaires et commerciaux sous Apache 2.0. Les contenus tiers ont leurs propres conditions.',
'Cita obligatoria al redactar un artículo|Cite la versión utilizada y el artículo de Aether indicado en Inicio en el texto y la bibliografía. Hasta su publicación, cite el programa. Esta regla de redacción no añade condiciones a la licencia.|El código original se ofrece gratis para uso personal, académico y comercial bajo Apache 2.0. Los contenidos de terceros tienen condiciones propias.'
]);
section('home extensions headline web workspace manual ai humanSub aiSub',[
'Home|Extensions|Open-source quantum chemistry software|Open in browser|Go to workspace|How to use Aether|For AI|Choose a method and follow an illustrated workflow.|Connect an agent, run a study and verify the results.',
'ホーム|拡張機能|オープンソース量子化学計算ソフトウェア|Web版を開く|ワークスペースへ移動する|Aether の使い方|AI向けガイド|図を見ながら、系に合う計算手法と手順を選ぶ。|AIの接続から計算の実行、結果の検証まで。',
'홈|확장 기능|오픈 소스 양자화학 계산 소프트웨어|웹 버전 열기|작업 공간으로 이동|Aether 사용법|AI 가이드|그림을 보며 계에 맞는 계산 방법과 절차를 선택하세요.|에이전트 연결부터 계산 실행과 결과 검증까지.',
'首页|扩展功能|开源量子化学计算软件|打开网页版|前往工作区|如何使用 Aether|AI 指南|通过图解选择适合体系的计算方法和流程。|连接智能体、运行计算并验证结果。',
'首頁|擴充功能|開源量子化學計算軟體|開啟網頁版|前往工作區|如何使用 Aether|AI 指南|透過圖解選擇適合系統的計算方法與流程。|連接代理程式、執行計算並驗證結果。',
'الرئيسية|الإضافات|برنامج مفتوح المصدر لحسابات كيمياء الكم|افتح في المتصفح|الانتقال إلى مساحة العمل|كيفية استخدام Aether|دليل الذكاء الاصطناعي|اختر الطريقة المناسبة واتبع الخطوات المصوّرة.|اربط الوكيل ونفّذ الدراسة وتحقّق من النتائج.',
'होम|एक्सटेंशन|क्वांटम रसायन की गणना के लिए ओपन सोर्स सॉफ़्टवेयर|वेब संस्करण खोलें|कार्यस्थान पर जाएँ|Aether का उपयोग कैसे करें|AI गाइड|चित्रों की मदद से प्रणाली के लिए सही विधि और चरण चुनें।|एजेंट जोड़ें, गणना चलाएं और नतीजों की पुष्टि करें।',
'Startseite|Erweiterungen|Open-Source-Software für Quantenchemie|Im Browser öffnen|Zum Arbeitsbereich|So verwenden Sie Aether|Für KI|Mit Abbildungen zur passenden Methode und zum ersten Ergebnis.|Agenten verbinden, Studien ausführen und Ergebnisse prüfen.',
'Accueil|Extensions|Logiciel libre de chimie quantique|Ouvrir dans le navigateur|Accéder à l’espace de travail|Comment utiliser Aether|Pour l’IA|Choisissez une méthode et suivez les étapes illustrées.|Connectez un agent, lancez une étude et vérifiez les résultats.',
'Inicio|Extensiones|Software de química cuántica de código abierto|Abrir en el navegador|Ir al espacio de trabajo|Cómo usar Aether|Para IA|Elige el método adecuado con una guía ilustrada paso a paso.|Conecta un agente, realiza un estudio y verifica los resultados.'
]);
section('manuscriptPDF',[
'Read the manuscript',
'原稿を読む',
'원고 읽기',
'阅读论文手稿',
'閱讀論文手稿',
'اقرأ المخطوطة',
'पांडुलिपि पढ़ें',
'Manuskript lesen',
'Lire le manuscrit',
'Leer el manuscrito'
]);
extend(messages);
section('visitors visitorTotal visitorCountries visitorOther visitorNote visitorOff visitorLoading visitorError visitorNone',[
'Visitors worldwide|Total visitors|Top 9 countries and regions|Other|Each browser is counted once, by the location of its first visit. Clearing site data can result in another visit.|Counter not connected|Loading counts…|Counts unavailable|No visits recorded yet.',
'世界からのアクセス|累計訪問者数|上位9か国・地域|その他|ブラウザごとに初回のアクセス地域で1件と数えます。サイトデータを削除すると再度数えることがあります。|集計先に未接続|集計中…|集計を取得できません|まだ訪問記録はありません。',
'전 세계 방문자|누적 방문자 수|상위 9개 국가 및 지역|기타|브라우저별로 첫 방문 지역에서 한 번 집계합니다. 사이트 데이터를 지우면 다시 집계될 수 있습니다.|집계 서비스 미연결|불러오는 중…|집계를 가져올 수 없습니다|아직 방문 기록이 없습니다.',
'全球访客|累计访客数|排名前九的国家和地区|其他|按每个浏览器首次访问的地区统计一次。清除网站数据后可能重复统计。|未连接统计服务|正在加载…|无法获取统计数据|暂无访问记录。',
'全球訪客|累計訪客數|前九名國家和地區|其他|依各瀏覽器首次造訪的地區計算一次。清除網站資料後可能重複計算。|未連接統計服務|載入中…|無法取得統計資料|尚無造訪紀錄。',
'الزوار حول العالم|إجمالي الزوار|أول تسع دول ومناطق|أخرى|يُحسب كل متصفح مرة حسب مكان الزيارة الأولى. قد يتكرر العد إذا مسحت بيانات الموقع.|العداد غير متصل|جارٍ التحميل…|الإحصاءات غير متاحة|لم تُسجل أي زيارات بعد.',
'दुनिया भर के आगंतुक|कुल आगंतुक|शीर्ष 9 देश और क्षेत्र|अन्य|हर ब्राउज़र को पहली बार आने वाले क्षेत्र के अनुसार एक बार गिना जाता है। साइट का डेटा मिटाने पर गिनती दोबारा हो सकती है।|गणना सेवा जुड़ी नहीं है|गिनती लोड हो रही है…|गिनती उपलब्ध नहीं है|अभी तक कोई विज़िट दर्ज नहीं हुई है।',
'Besucher weltweit|Besucher gesamt|Die 9 häufigsten Länder und Regionen|Sonstige|Jeder Browser zählt einmal am Ort des ersten Besuchs. Nach dem Löschen der Websitedaten kann er erneut gezählt werden.|Zähler nicht verbunden|Daten werden geladen…|Daten nicht verfügbar|Noch keine Besuche.',
'Visiteurs dans le monde|Total des visiteurs|Les 9 premiers pays et régions|Autres|Chaque navigateur est compté une fois au lieu de la première visite. Effacer les données du site peut entraîner un nouveau comptage.|Compteur non connecté|Chargement…|Statistiques indisponibles|Aucune visite enregistrée.',
'Visitantes en el mundo|Total de visitantes|Los 9 países y regiones principales|Otros|Cada navegador cuenta una vez según la ubicación de su primera visita. Borrar los datos del sitio puede repetir el conteo.|Contador sin conectar|Cargando…|Datos no disponibles|Aún no se han registrado visitas.'
]);
section('reservedDoi',[
  'Zenodo DOI reserved · record pending publication',
  'Zenodo DOI は予約済みです。記録の公開後にリンクが有効になります。',
  'Zenodo DOI 예약됨 · 공개 대기 중',
  'Zenodo DOI 已预留，记录尚未发布',
  'Zenodo DOI 已預留，記錄尚未發布',
  'تم حجز معرّف Zenodo DOI بانتظار النشر',
  'Zenodo DOI आरक्षित है। प्रकाशन अभी बाकी है।',
  'Zenodo-DOI reserviert · Veröffentlichung steht aus',
  'DOI Zenodo réservé · publication en attente',
  'DOI de Zenodo reservado · publicación pendiente'
]);
section('noPaperDOI guideTitle',[
  'No paper DOI listed yet.|How to make Aether Package',
  '論文の DOI は未掲載です。|Aether パッケージの作り方',
  '논문 DOI는 아직 등록되지 않았습니다.|Aether 패키지 만들기',
  '尚未列出论文 DOI。|如何制作 Aether 扩展包',
  '尚未列出論文 DOI。|如何製作 Aether 套件',
  'لم يُدرج معرّف DOI للبحث بعد.|طريقة إنشاء حزمة Aether',
  'शोधपत्र का DOI अभी सूचीबद्ध नहीं है।|Aether पैकेज कैसे बनाएँ',
  'Für die Veröffentlichung ist noch kein DOI angegeben.|Ein Aether-Paket erstellen',
  'Le DOI de l’article n’est pas encore indiqué.|Créer un paquet Aether',
  'Aún no se indica el DOI del artículo.|Cómo crear un paquete de Aether'
]);
section('windows mac linux edition dl pending install paper unpublished citation license terms',[
'Windows|Mac|Linux|Edition|Download|Get the desktop versions on the Aether website.|Extract the full ZIP before launching. Linux includes setup scripts.|Paper & citation|Unpublished|Cite the software version, methods and engines. Include the geometry, basis, charge, multiplicity and convergence settings.|License|The default for original package material is CC BY 4.0. Check the license of each tool, dataset and model separately.',
'Windows版|Mac版|Linux版|エディション|ダウンロード|デスクトップ版はAether公式サイトからダウンロードできます。|ZIP全体を展開してから起動します。Linux版にはセットアップスクリプトが含まれます。|論文・引用|未公開|ソフトウェアの版、手法、計算エンジンを引用し、構造、基底、電荷、多重度、収束条件を記録してください。|ライセンス|自作パッケージのオリジナル部分の既定はCC BY 4.0です。各ツール、データセット、モデルのライセンスは個別に確認してください。',
'Windows용|Mac용|Linux용|버전|다운로드|데스크톱 버전은 Aether 공식 사이트에서 다운로드할 수 있습니다.|ZIP 전체를 푼 후 실행하세요. Linux에는 설치 스크립트가 포함됩니다.|논문 및 인용|미공개|소프트웨어 버전과 방법, 엔진을 인용하고 구조, 기저, 전하, 다중도, 수렴 조건을 기록하세요.|라이선스|직접 만든 패키지의 원본 자료는 기본적으로 CC BY 4.0입니다. 각 도구, 데이터 세트, 모델의 라이선스를 확인하세요.',
'Windows 版|Mac 版|Linux 版|版本|下载|桌面版可在 Aether 官网下载。|启动前请完整解压 ZIP。Linux 版包含安装脚本。|论文与引用|未发表|请引用软件版本、方法和引擎，并记录结构、基组、电荷、多重度和收敛条件。|许可证|自制扩展包的原创内容默认采用 CC BY 4.0。请分别核对工具、数据集和模型的许可证。',
'Windows 版|Mac 版|Linux 版|版本|下載|桌面版可從 Aether 官網下載。|啟動前請完整解壓縮 ZIP。Linux 版包含安裝指令碼。|論文與引用|未發表|請引用軟體版本、方法和引擎，並記錄結構、基組、電荷、多重度與收斂條件。|授權條款|自製套件的原創內容預設使用 CC BY 4.0。請個別確認工具、資料集和模型的授權。',
'ويندوز|ماك|لينكس|الإصدار|تنزيل|يمكن تنزيل إصدارات سطح المكتب من موقع Aether الرسمي.|فكّ ضغط ملف ZIP بالكامل قبل التشغيل. يتضمن إصدار لينكس برامج نصية للتثبيت.|البحث والاستشهاد|لم يُنشر بعد|اذكر إصدار البرنامج والطرق والمحركات وسجّل البنية ومجموعة الأساس والشحنة والتعددية ومعايير التقارب.|الترخيص|الترخيص الافتراضي للمحتوى الأصلي للحزمة هو CC BY 4.0. راجع ترخيص كل أداة ومجموعة بيانات ونموذج على حدة.',
'Windows|Mac|Linux|संस्करण|डाउनलोड|डेस्कटॉप संस्करण Aether की आधिकारिक वेबसाइट से डाउनलोड करें।|चलाने से पहले पूरी ZIP फ़ाइल निकालें। Linux में सेटअप स्क्रिप्ट हैं।|शोधपत्र और उद्धरण|अप्रकाशित|सॉफ़्टवेयर का संस्करण, विधि और इंजन उद्धृत करें। संरचना, बेसिस, आवेश, बहुलता और अभिसरण की शर्तें दर्ज करें।|लाइसेंस|पैकेज में आपकी मूल सामग्री के लिए डिफ़ॉल्ट CC BY 4.0 है। हर टूल, डेटासेट और मॉडल का लाइसेंस अलग से जांचें।',
'Windows|Mac|Linux|Ausgabe|Herunterladen|Die Desktop-Versionen gibt es auf der Aether-Website.|Vor dem Start das ZIP vollständig entpacken. Linux enthält Installationsskripte.|Publikation und Zitation|Unveröffentlicht|Softwareversion, Methoden und Programme zitieren. Geometrie, Basissatz, Ladung, Multiplizität und Konvergenzkriterien angeben.|Lizenz|Für eigene Paketinhalte gilt standardmäßig CC BY 4.0. Lizenzen der Werkzeuge, Datensätze und Modelle einzeln prüfen.',
'Windows|Mac|Linux|Édition|Télécharger|Les versions de bureau sont disponibles sur le site officiel d’Aether.|Décompressez toute l’archive ZIP. La version Linux comprend des scripts d’installation.|Article et citation|Non publié|Citez la version du logiciel, les méthodes et les moteurs. Indiquez géométrie, base, charge, multiplicité et critères de convergence.|Licence|Le contenu original des paquets est par défaut sous CC BY 4.0. Vérifiez séparément la licence de chaque outil, jeu de données et modèle.',
'Windows|Mac|Linux|Edición|Descargar|Las versiones de escritorio se pueden descargar desde el sitio web de Aether.|Descomprime todo el ZIP antes de empezar. Linux incluye scripts de instalación.|Artículo y cita|Sin publicar|Cita la versión del programa, los métodos y los motores. Incluye geometría, base, carga, multiplicidad y criterios de convergencia.|Licencia|El material original de los paquetes usa CC BY 4.0 por defecto. Revisa por separado las licencias de herramientas, datos y modelos.'
]);
section('orbital intro reference search all none copy copied full prompt tip',[
'Ethylene π orbital as the carbon–carbon bond stretches and contracts|Getting started|Technical reference · English|Search by method, command or keyword|All topics|No matching entries. Try another term or topic.|Copy|Copied|Download full guide|Copy Prompt|Ask your chat assistant for a link to calculate the vertical excitations of formaldehyde. Replace [AETHER_WEB_URL] with the address of the web app.',
'炭素間の結合の伸縮に伴うエチレンのπ軌道の変化|操作手順|技術リファレンス・英語|手法・コマンド・キーワードで検索|すべての分野|該当する項目がありません。語句か分野を変えてください。|コピー|コピーしました|ガイド全文を保存|指示をコピー|ホルムアルデヒドの垂直励起を計算するリンクをAIに依頼します。[AETHER_WEB_URL] はWeb版のURLに置き換えてください。',
'탄소 간 결합 길이에 따른 에틸렌 π 오비탈의 변화|시작하기|기술 참조 · 영어|방법, 명령 또는 키워드로 검색|모든 주제|일치하는 항목이 없습니다. 검색어나 주제를 바꾸세요.|복사|복사됨|전체 가이드 저장|프롬프트 복사|AI에 포름알데히드 수직 여기 계산 링크를 요청합니다. [AETHER_WEB_URL]을 웹 앱 주소로 바꾸세요.',
'碳碳键伸缩时乙烯 π 轨道的变化|快速入门|技术参考 · 英文|搜索方法、命令或关键词|所有主题|无匹配项。请更改搜索词或主题。|复制|已复制|保存完整指南|复制提示词|让 AI 提供计算甲醛垂直激发的链接。将 [AETHER_WEB_URL] 替换为网页版地址。',
'碳碳鍵伸縮時乙烯 π 軌域的變化|快速入門|技術參考 · 英文|搜尋方法、指令或關鍵字|全部主題|沒有符合的項目。請更改關鍵字或主題。|複製|已複製|儲存完整指南|複製提示詞|請 AI 提供計算甲醛垂直激發的連結。將 [AETHER_WEB_URL] 換成網頁版網址。',
'مدار π للإيثيلين مع تمدد وتقلص الرابطة بين ذرتي الكربون|البدء|المرجع التقني بالإنجليزية|ابحث عن طريقة أو أمر أو كلمة|كل المواضيع|لا نتائج. غيّر الكلمات أو الموضوع.|نسخ|تم النسخ|تنزيل الدليل الكامل|نسخ الطلب|اطلب من المساعد رابطًا لحساب الإثارات الرأسية للفورمالدهيد. استبدل [AETHER_WEB_URL] بعنوان تطبيق الويب.',
'कार्बन बंध की लंबाई के साथ बदलता एथिलीन का π कक्षक|शुरुआत|तकनीकी संदर्भ · अंग्रेज़ी|विधि, कमांड या शब्द खोजें|सभी विषय|कुछ नहीं मिला। शब्द या विषय बदलें।|कॉपी करें|कॉपी किया|पूरी गाइड सहेजें|प्रॉम्प्ट कॉपी करें|फ़ॉर्मैल्डिहाइड के ऊर्ध्वाधर उत्तेजन की गणना का लिंक मांगें। [AETHER_WEB_URL] की जगह वेब ऐप का पता लिखें।',
'π-Orbital von Ethen bei Dehnung und Stauchung der C–C-Bindung|Einstieg|Technische Referenz · Englisch|Methode, Befehl oder Stichwort suchen|Alle Themen|Keine Treffer. Suchbegriff oder Thema ändern.|Kopieren|Kopiert|Gesamtes Handbuch laden|Prompt kopieren|Bitte die KI um einen Link für vertikale Anregungen von Formaldehyd. [AETHER_WEB_URL] durch die Web-App-Adresse ersetzen.',
'Orbitale π de l’éthylène selon la longueur de la liaison carbone-carbone|Prise en main|Référence technique · anglais|Rechercher une méthode, une commande ou un mot|Tous les thèmes|Aucun résultat. Modifiez la recherche ou le thème.|Copier|Copié|Télécharger le guide complet|Copier le prompt|Demandez un lien de calcul des excitations verticales du formaldéhyde. Remplacez [AETHER_WEB_URL] par l’adresse de l’application web.',
'Orbital π del etileno al variar la longitud del enlace carbono-carbono|Primeros pasos|Referencia técnica · inglés|Buscar por método, comando o palabra|Todos los temas|Sin resultados. Cambia el término o el tema.|Copiar|Copiado|Descargar guía completa|Copiar instrucción|Pide un enlace para calcular las excitaciones verticales del formaldehído. Sustituye [AETHER_WEB_URL] por la dirección de la aplicación web.'
]);

section('researchInstall',[
"Extract the ZIP and open Aether-Research. On first launch, allow the download of Python, Node.js, PySCF and Qiskit Aer (2 GB free space). Lite works offline without setup.",
"ZIPを展開して「Aether-Research」を開きます。初回はPython、Node.js、PySCF、Qiskit Aerのダウンロードを許可してください（空き容量2 GB）。Liteはセットアップ不要でオフラインでも使えます。",
"ZIP 파일을 풀고 Aether-Research를 여세요. 처음 실행할 때 Python, Node.js, PySCF, Qiskit Aer 다운로드를 허용하세요(여유 공간 2 GB). Lite는 설치 없이 오프라인으로 사용할 수 있습니다.",
"解压 ZIP 并打开 Aether-Research。首次启动时请允许下载 Python、Node.js、PySCF 和 Qiskit Aer（需要 2 GB 可用空间）。Lite 无需安装，可离线运行。",
"解壓縮 ZIP 並開啟 Aether-Research。首次啟動時請允許下載 Python、Node.js、PySCF 和 Qiskit Aer（需 2 GB 可用空間）。Lite 無需安裝，可離線使用。",
"فك ضغط ZIP وافتح Aether-Research. عند التشغيل الأول، اسمح بتنزيل Python وNode.js وPySCF وQiskit Aer. تحتاج إلى مساحة فارغة قدرها 2 غيغابايت. يعمل Lite دون اتصال أو تثبيت.",
"ZIP को निकालें और Aether-Research खोलें। पहली बार Python, Node.js, PySCF और Qiskit Aer डाउनलोड करने की अनुमति दें। 2 GB खाली जगह चाहिए। Lite बिना इंस्टॉल किए ऑफलाइन चलता है।",
"ZIP entpacken und Aether-Research öffnen. Beim ersten Start den Download von Python, Node.js, PySCF und Qiskit Aer zulassen (2 GB freier Speicher). Lite läuft offline ohne Installation.",
"Décompressez le ZIP et ouvrez Aether-Research. Au premier démarrage, autorisez le téléchargement de Python, Node.js, PySCF et Qiskit Aer (2 Go libres). Lite fonctionne hors ligne sans installation.",
"Descomprime el ZIP y abre Aether-Research. Al iniciar por primera vez, permite la descarga de Python, Node.js, PySCF y Qiskit Aer (2 GB libres). Lite funciona sin conexión ni instalación."
]);

section('gaPrivacy',[
'Privacy & cookies',
'プライバシーとCookie',
'개인정보 및 쿠키',
'隐私与 Cookie',
'隱私權與 Cookie',
'الخصوصية وملفات تعريف الارتباط',
'निजता और कुकी',
'Datenschutz und Cookies',
'Confidentialité et cookies',
'Privacidad y cookies',
]);
