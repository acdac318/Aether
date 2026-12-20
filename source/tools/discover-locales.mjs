// Order follows site-locales.mjs. Technical tags in English are stable search terms.
const labels=[
'Open Problems|Calculation database|Package directory|Topics|First calculation|What the paper identified|Research challenges reported in the cited papers. Check later work before choosing a topic. Resource tags refer to the first exercise.|Calculation records from Aether. Open a row to inspect the exact settings. Local imports stay in this tab.|Load local JSONL|Save JSON|Previous|Next|Bundled, versioned examples. Review the files before running a package.|Check the file format|No result|All systems',
'未解決問題|計算データベース|パッケージ一覧|分野|まず試す計算|論文で指摘された課題|各論文の発表時点での研究課題です。着手前にその後の研究を確認してください。計算環境のタグは最初の演習に必要な環境です。|Aetherで計算したデータです。各行を開くと入力条件を確認できます。読み込んだファイルはこのタブ内だけで扱います。|手元のJSONLを開く|JSONを保存|前へ|次へ|同梱のサンプルです。利用前にバージョンと内容を確認してください。|ファイル形式を確認してください|該当なし|すべての系',
'미해결 문제|계산 데이터베이스|패키지 목록|분야|첫 계산|논문에서 제시한 과제|논문 발표 당시의 연구 과제입니다. 후속 연구를 확인하세요. 계산 환경 태그는 첫 연습용입니다.|Aether 계산 결과입니다. 행을 열어 조건을 확인하세요. 파일은 이 탭에서만 사용합니다.|로컬 JSONL 열기|JSON 저장|이전|다음|버전별 내장 예제입니다. 실행 전 파일을 확인하세요.|파일 형식을 확인하세요|결과 없음|모든 계',
'未解决的问题|计算数据库|扩展包目录|领域|首次计算|论文指出的课题|这些问题由所引论文提出。请确认后续进展。资源标签指首次练习的需求。|Aether 计算记录。展开查看条件。导入的内容仅在此标签页中处理。|打开本地 JSONL|保存 JSON|上一页|下一页|内置的版本化示例。运行前请检查文件。|请检查文件格式|无结果|所有体系',
'未解問題|計算資料庫|套件目錄|領域|首次計算|論文指出的課題|這些問題由所引論文提出。請確認後續進展。資源標籤指首次練習的需求。|Aether 計算紀錄。展開查看條件。匯入內容僅在此分頁中處理。|開啟本機 JSONL|儲存 JSON|上一頁|下一頁|內建的版本化範例。執行前請檢查檔案。|請確認檔案格式|沒有結果|所有系統',
'مسائل مفتوحة|قاعدة الحسابات|دليل الحزم|المجالات|الحساب الأول|التحدي حسب البحث|تحديات وردت في الأوراق المشار إليها. راجع الأبحاث اللاحقة. وسوم الموارد تخص التمرين الأول.|سجلات حسابات Aether. افتح الصف لمراجعة الشروط. الملفات المستوردة تبقى في علامة التبويب هذه.|افتح JSONL محليًا|حفظ JSON|السابق|التالي|أمثلة مرفقة بإصدارات محددة. افحص الملفات قبل التشغيل.|تحقق من تنسيق الملف|لا نتائج|كل الأنظمة',
'अनसुलझे प्रश्न|गणना डेटाबेस|पैकेज सूची|विषय|पहली गणना|शोधपत्र में बताई गई चुनौती|ये उद्धृत शोधपत्रों की चुनौतियां हैं। बाद के शोध की जांच करें। संसाधन टैग पहले अभ्यास के लिए हैं।|Aether के रिकॉर्ड। शर्तें देखने के लिए पंक्ति खोलें। आयातित डेटा इसी टैब में रहता है।|स्थानीय JSONL खोलें|JSON सहेजें|पिछला|अगला|साथ में दिए उदाहरण। चलाने से पहले फ़ाइलें जांचें।|फ़ाइल का प्रारूप जांचें|कोई परिणाम नहीं|सभी प्रणालियां',
'Offene Fragen|Rechendatenbank|Paketverzeichnis|Themen|Erste Rechnung|Problem laut Publikation|Aufgaben aus den genannten Arbeiten. Neuere Forschung prüfen. Ressourcenangaben gelten für die erste Übung.|Aether-Ergebnisse mit aufklappbaren Eingaben. Lokale Importe bleiben in diesem Tab.|Lokale JSONL öffnen|JSON speichern|Zurück|Weiter|Mitgelieferte Beispiele. Dateien vor dem Ausführen prüfen.|Dateiformat prüfen|Kein Ergebnis|Alle Systeme',
'Questions ouvertes|Base de calculs|Catalogue des paquets|Thèmes|Premier calcul|Problème identifié|Défis signalés dans les publications citées. Vérifiez les avancées récentes. Les ressources concernent le premier exercice.|Ouvrez une entrée pour consulter les paramètres. Les imports restent dans cet onglet.|Ouvrir un JSONL local|Enregistrer en JSON|Précédent|Suivant|Exemples fournis. Vérifiez les fichiers avant toute exécution.|Vérifiez le format du fichier|Aucun résultat|Tous les systèmes',
'Problemas abiertos|Base de cálculos|Catálogo de paquetes|Temas|Primer cálculo|Reto identificado|Retos mencionados en las publicaciones citadas. Revisa los avances posteriores. Los recursos corresponden al primer ejercicio.|Abre un registro para ver los parámetros. Los archivos importados se quedan en esta pestaña.|Abrir JSONL local|Guardar JSON|Anterior|Siguiente|Ejemplos incluidos. Revisa los archivos antes de ejecutarlos.|Comprueba el formato del archivo|Sin resultados|Todos los sistemas'
];
const fields='problems database packages topics first evidence scope dbNote importRows saveJson prev next packageNote invalid empty systems'.split(' ');
export function extend(dict){
  Object.values(dict).forEach((row,i)=>{
    const values=labels[i].split('|');
    if(values.length!==fields.length)throw Error('Incomplete discovery locale '+i);
    fields.forEach((k,j)=>row[k]=values[j]);
  });
}
