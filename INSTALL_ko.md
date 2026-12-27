# RotorDyn Studio 설치 안내

RotorDyn Studio는 해석 프로그램 하나로 모든 해석을 하며, 설치 없이 실행된다. `RotorDyn Studio.exe`를 두 번 누르면 예제
목록, 입력값, 모델 그림, 결과 그래프가 있는 화면이 열린다(2절). 언어 모델이 든 패키지에서는 원하는 해석을 말로 요청할 수
있으며, 인터넷이 없는 컴퓨터에서도 된다(3절). FreeCAD 1.1.4에 올리는 작업대(workbench)는 스케치와 솔리드로 모델을 만들
때 쓰는 선택 사항이다(4~6절). 예제는 `cpp\examples\README.md`, 입력 덱은 `cpp\doc\INPUT.md`(이상 영문), 작업대는
`docs\user_guide_ko.md`에서 설명한다.

이 문서에서 "패키지 폴더"는 패키지 압축을 푼 폴더이고, `<FreeCAD>`는 `bin\freecad.exe`가 들어 있는 FreeCAD
폴더(`...\FreeCAD_1.1.4-Windows-x86_64-py311`)이다. 명령은 패키지 폴더에서 PowerShell로 실행한다.

## 1. 패키지

GitHub 릴리스는 패키지 `RotorDynStudio_<날짜>_public.zip`을 제공한다. 파일 이름의 `<날짜>`는 릴리스 날짜이다. 패키지에는
FreeCAD가 들어 있지 않다.

| 폴더 또는 파일 | 내용 |
|---|---|
| `RotorDyn Studio.exe` | 시작 프로그램. `bin\rotordyn.exe`의 화면을 연다 |
| `bin\rotordyn.exe` | 해석 프로그램 (모든 해석과 전처리, 화면) |
| `cpp\` | 해석 프로그램의 소스, 입력 설명서, 예제 덱, 시험 |
| `gaspath\` | 엔진 가스 경로 라이브러리와 엔진 파일 |
| `RotorDyn\` | FreeCAD 작업대와 지지부 변환기 |
| `examples\` | 작업대의 예제 문서와 엔진 모델의 설명 (P400, T700, TPE331) |
| `docs\` | 사용자 안내서와 참고 문서 |
| `tests\` | 작업대와 변환기의 시험, 시험 모델과 저장된 결과 |
| `llm\` | 언어 모델과 그 실행 프로그램 (3절). GitHub 릴리스의 패키지에는 없다 |
| `LICENSE`, `LICENSE_NOTES.md`, `licenses\` | 라이선스 |
| `install_all.ps1`, `install_workbench.ps1` | 작업대의 설치 스크립트 |
| `MANIFEST.txt` | 모든 파일의 크기와 SHA-256 |

패키지는 시스템 설정, 레지스트리, 환경 변수, PATH를 바꾸지 않는다.

**라이선스.** 이 프로젝트의 코드는 BSD-3-Clause이다(`LICENSE`). `rotordyn.exe`에는 선형 대수 라이브러리 Eigen(MPL-2.0)과
컴파일러의 실행 라이브러리가 들어 있다. FreeCAD는 LGPL-2.1-or-later의 별도 프로그램이다. 전체 목록은 `LICENSE_NOTES.md`,
원문은 `licenses\`에 있다.

## 2. 시작: 예제 실행

1. 패키지의 압축을 풀고 `RotorDyn Studio.exe`를 두 번 누른다. 예제 목록이 있는 창이 열린다.
2. 예제를 고른다. 모델 그림과 바꿀 수 있는 입력값이 나온다. 처음에는 "첫 예제: 원판이 달린 축과 베어링 2개"를 고른다.
3. "해석 실행"을 누른다. 계산이 끝나면 같은 화면에 주요 결과와 그래프가 나온다.

![첫 예제의 화면](docs/img/studio_example_ko.png)

| 할 일 | 방법 |
|---|---|
| 입력값 바꾸기 | 입력 칸의 값을 바꾸면 모델 그림도 바뀐다. "처음 값으로"를 누르면 예제의 값으로 돌아간다 |
| 내 모델 만들기 | "내 모델로 저장"은 예제를 `my_decks` 폴더에 복사하고, "입력 파일 편집"은 덱의 내용을 연다. 잘못된 입력은 줄 번호와 함께 표시된다 |
| 그래프 읽기 | 가로로 끌면 구간이 확대된다. "표"는 값을 보이고 "그림 저장"은 PNG 파일을 만든다 |
| 지난 결과 보기 | 실행마다 `runs` 폴더에 덱의 사본, CSV 파일, 보고서 `report.html`이 남는다. 목록의 "해석 결과"에서 다시 연다 |
| 다른 해석 해 보기 | 목록의 "기본 기능"에 있는 예제 11개는 보의 처짐, 기구 운동, 기계의 기동, 기어의 치면 힘, 유성기어, 회전 블레이드, 프로펠러, 제자리 비행 로터, 날개, 엔진 성능, 멈춘 회전자의 냉각을 하나씩 계산한다. 값을 바꾸어 다른 모델의 출발점으로 쓴다 |
| 문헌 값과 비교 | 목록의 "문헌과 비교"에 있는 예제 4개는 계산값을 NASA 보고서와 제원표의 값과 나란히 보인다 |

화면은 Edge나 Chrome의 창에 나오며 인터넷 연결 없이 이 컴퓨터 안에서만 동작한다. 창을 닫으면 프로그램도 끝난다. 해석이
실행 중이면 그 해석이 끝난 뒤에 끝난다. 압축을 푼 폴더에 쓸 수 없으면 `my_decks`와 `runs`는
`%LOCALAPPDATA%\RotorDynStudio`에 만들어진다.

덱 파일을 `bin\rotordyn.exe` 위에 끌어다 놓아도 해석이 실행되고, 끝나면 보고서가 열린다. 명령줄에서는 다음과 같이 실행한다.
결과는 `<덱 이름>_results` 폴더에 기록되며, `-o`로 결과 폴더를, `-j`로 스레드 수를 정한다.

```
bin\rotordyn.exe cpp\examples\t700_lateral.rdk
bin\rotordyn.exe cpp\examples\airplane_wakes.rdk -o C:\Temp\airplane -j 8
```

`rotordyn.exe`에는 64비트 Windows 10 또는 11만 있으면 된다. 덱은 UTF-8로 저장한다. 프로그램에는 디지털 서명이 없으므로,
인터넷에서 받은 파일을 처음 실행할 때 Windows가 경고할 수 있다. 받은 zip의 SHA-256은 릴리스 페이지의 값과 비교한다.

패키지, FreeCAD, 문서, 결과를 둔 폴더의 이름에는 한글, 빈칸, 괄호, 쉼표, `&`, `'`, `#`와 Windows의 코드 페이지에 없는
글자를 쓸 수 있다. 다만 다음 두 가지는 FreeCAD 1.1.4와 Windows의 제한이다.

- `freecadcmd.exe`는 명령줄로 받은 스크립트의 경로에 한글이 있으면 그 스크립트를 실행하지 않는다. 스크립트가 있는 폴더로 옮겨
  파일 이름만 준다.
- Windows 10에서 `rotordyn.exe`의 한글 경로는 버전 1903(2019년 5월)부터 된다.

## 3. 말로 해석 요청: 언어 모델

`llm` 폴더에 언어 모델이 있으면 화면에 "새 요청" 단추가 나온다. 원하는 해석을 한국어나 영어로 쓰면 언어 모델이 입력
덱을 쓰고, `rotordyn`이 덱을 검사하고 계산하며, 언어 모델이 결과를 정리한다. 값은 모두 `rotordyn`이 계산한다. 언어 모델은 이
컴퓨터에서 실행되므로 인터넷, 계정, 사용 요금이 필요 없고, 요청 내용은 컴퓨터 밖으로 나가지 않는다.

**인터넷이 없는 컴퓨터에 설치.** `llm` 폴더가 든 패키지 `RotorDynStudio_<날짜>_offline`은 폴더 전체를 외장 드라이브로
옮기고 `RotorDyn Studio.exe`를 실행하면 된다. 따로 설치하거나 받을 것은 없다. 모델 파일 하나가 23.7 GB이므로 드라이브의
파일 시스템은 exFAT이나 NTFS여야 한다(FAT32는 4 GB까지). 내장 SSD에 두면 모델을 읽는 시간이 짧다. 이 패키지에는 FreeCAD
1.1.4의 압축 파일도 `freecad\`에 들어 있어, 작업대도 인터넷 없이 설치된다(4절). 옮긴 모델 파일이 온전한지는 PowerShell에서
`Get-FileHash llm\model\*.gguf`의 값을 `MANIFEST.txt`의 값과 비교해 확인한다.

| 항목 | 내용 |
|---|---|
| 언어 모델 | Qwen4-35B-A3B 4비트 양자화 판 (35.2 GB, Apache-2.0) |
| 실행 프로그램 | llama.cpp b13721 (0.8 GB, MIT). NVIDIA 그래픽 카드(드라이버 580 이상), 다른 그래픽 카드(Vulkan), 프로세서 가운데 되는 것을 프로그램이 고른다 |
| 권장 사양 | 주 메모리 32 GB 이상, 그래픽 메모리 8 GB 이상, SSD. 그래픽 카드가 없어도 되지만 답이 몇 배 느리다 |
| 걸리는 시간 | 시험한 PC(i9-13900KF, RTX 4070 Ti 12 GB, NVMe)에서 모델 준비는 CUDA 20~30초, Vulkan 약 40초, 보통의 요청 하나는 CUDA 30~40초, Vulkan 45~60초. 그래픽 카드 없이 프로세서만 쓰면 준비 약 3분, 요청 하나에 2~4분. CUDA로 시험한 요청 162건은 절반이 1분 안에, 열에 아홉이 3분 안에 끝났고, 가장 긴 것은 19분이었다. 설명서를 여러 번 찾아 읽는 해석이 오래 걸린다 |

**요청 방법**

1. "새 요청"을 누르고 축과 원판의 치수, 베어링의 위치와 강성, 회전수 범위, 알고 싶은 값을 쓴다.
2. 화면에 덱 작성, 검사, 계산의 진행이 나온다. "중지"를 누르면 멈춘다.
3. 답과 함께 모델 그림, 입력값, 그래프가 나온다. 이어서 "베어링 강성을 두 배로 하면?"처럼 조건을 바꾸어 물을 수 있다.

![요청과 답의 화면](docs/img/studio_request_ko.png)

예제나 내 모델에서 "말로 바꾸기"를 누르면 그 모델에 대한 요청이 된다. 엔진 예제는 입력값뿐 아니라 베어링이나 원판 같은 부품도
말로 바꾸거나 더할 수 있다. 축의 진동과 함께 하중을 받는 구조, 기구, 기계의 기동, 유성기어, 회전 블레이드, 엔진 성능, 프로펠러,
날개, 헬리콥터 로터의 해석도 말로 요청할 수 있다. 익형 표와 같은 내 자료 파일은
`my_decks` 폴더에 넣고 요청에 파일 이름을 쓴다. 확인을 마친 내 모델은 다음 요청의 본보기가 된다. "내 덱 test_rig에서 가운데
원판을 8 kg으로 바꿔 줘"처럼 이름을 쓰면 언어 모델이 그 덱을 읽고 고치거나 같은 방식으로 새 덱을 쓴다.

**확인할 것.** 결과마다 입력값이 "주신 값", "가정한 값", "계산한 값", "예제의 값", "해석 설정"으로 나뉘어 나온다. 모델 그림이
생각한 기계와 같은지, 가정한 값과 계산한 값의 식을 받아들일 수 있는지 확인한다. 언어 모델은 틀릴 수 있다. 시험한 요청과 결과, 검사 방법, 다른 모델을 쓰는
방법, GitHub의 패키지에 `llm` 폴더를 더하는 방법은 `cpp\doc\ASSISTANT.md`(영문)에 있다.

## 4. 작업대 설치: FreeCAD가 없는 경우

FreeCAD 공식 GitHub 릴리스 페이지에서 FreeCAD 1.1.4 휴대용 판 압축 파일을 받는다.

| 항목 | 값 |
|---|---|
| 배포처 | FreeCAD 공식 GitHub 릴리스 1.1.4 (https://github.com/FreeCAD/FreeCAD/releases/tag/1.1.4) |
| 파일 | `FreeCAD_1.1.4-Windows-x86_64-py311.7z` (418,088,341 bytes) |
| SHA-256 | `4828741fc91ee37fafcdb97a1abacb18b04ba451ac4372d9ff7a7349b36f4d6d` |
| 포함 | Python 3.11, numpy, scipy, matplotlib, PySide6, gmsh, CalculiX (유한요소 변환에 사용) |

패키지 폴더에서 다음을 실행한다. 압축 파일을 받은 뒤에는 인터넷 연결이 필요 없다.

```
powershell -ExecutionPolicy Bypass -File install_all.ps1 -Archive <7z 파일>
powershell -ExecutionPolicy Bypass -File install_all.ps1 -Archive <7z 파일> -Target D:\Tools     (FreeCAD를 둘 폴더 지정)
powershell -ExecutionPolicy Bypass -File install_all.ps1 -Archive <7z 파일> -CcxThreads 4        (CalculiX 스레드 설정도 함께)
```

`freecad\` 폴더에 FreeCAD 압축 파일과 라이선스 문서(`freecad\licenses\`)가 들어 있는 패키지에서는 `-Archive`가 필요 없다.

스크립트는 다음 순서로 동작한다.

1. 압축 파일의 SHA-256과 크기를 FreeCAD 1.1.4와 함께 공개된 값(위 표)과 비교한다. 같은 폴더에
   `<압축 파일 이름>-SHA256.txt`가 있으면 그 값과도 비교한다. 다르면 압축을 풀지 않고 멈춘다.
2. 대상 드라이브의 빈 공간(2.5 GB 이상)을 확인한다. 압축 파일의 경로에 Windows의 코드 페이지에 없는 글자(예: 한국어
   Windows의 `ö`)가 있으면 압축 파일을 대상 폴더에 잠시 복사하므로 3 GB가 필요하다.
3. Windows의 `tar.exe`로 `<Target>\FreeCAD_1.1.4-Windows-x86_64-py311\`에 압축을 푼다(2.2 GB, 1분에서 3분). `-Target`을
   주지 않으면 패키지 폴더의 상위 폴더에 푼다. 같은 이름의 폴더가 이미 있으면 멈추며, 그 FreeCAD를 그대로 쓰려면
   `-Reuse`를 준다.
4. 작업대를 복사 방식(`-Mode copy`, 기본)으로 `<FreeCAD>\Mod\RotorDyn`에 설치한다. 정션 방식은 `-Mode junction`이다.
5. 설치한 작업대가 `rotordyn.exe`를 찾는지, 그 프로그램이 실행되는지 확인하고 시작, 시험, 제거 명령을 보여 준다.

`-CcxThreads N`을 줄 때만 FreeCAD 사용자 설정 `Mod/Fem/Ccx/AnalysisNumCPUs`를 N으로 쓴다. 이 설정은 현재 Windows 사용자의
FreeCAD 설정 폴더(`%APPDATA%\FreeCAD`)에 저장된다. FreeCAD는 Windows에 등록되지 않는다(시작 메뉴, 파일 연결 없음).

제거는 다음 명령으로 한다. 작업대를 먼저 제거하고, `-RemoveFreeCAD`를 주면 이 스크립트가 푼 FreeCAD 폴더(표시 파일
`RDSTUDIO_EXTRACTED.txt`가 있는 폴더)만 지운다. 그 폴더 안에 정션이나 링크가 남아 있으면 지우지 않고 멈춘다.

```
powershell -ExecutionPolicy Bypass -File install_all.ps1 [-Target <폴더>] -Uninstall -RemoveFreeCAD
```

FreeCAD를 손으로 설치하려면 체크섬을 확인하고(아래 명령), 7-Zip 또는 `tar -xf <파일> -C <폴더>`로 압축을 푼 뒤 5절과 같이
작업대를 연결한다. 다른 FreeCAD 판에서는 시험하지 않았다.

```
Get-FileHash .\FreeCAD_1.1.4-Windows-x86_64-py311.7z -Algorithm SHA256
```

## 5. 작업대 설치: FreeCAD 1.1.4가 이미 있는 경우

기본은 디렉터리 정션(junction)이며, 이 경우 패키지 폴더를 옮기면 안 된다. 복사 방식은 `RotorDyn` 폴더를 `<FreeCAD>\Mod\`에
복사하고 패키지 경로를 `Mod\RotorDyn\RDSTUDIO_ROOT.txt`에 기록한다. 작업대는 이 경로에서 해석 프로그램과 예제를 찾는다.

```
powershell -ExecutionPolicy Bypass -File install_workbench.ps1 -FreeCAD "<FreeCAD>"              (정션)
powershell -ExecutionPolicy Bypass -File install_workbench.ps1 -FreeCAD "<FreeCAD>" -Mode copy   (복사)
powershell -ExecutionPolicy Bypass -File install_workbench.ps1 -FreeCAD "<FreeCAD>" -Uninstall   (제거)
```

제거할 때 정션은 링크만 지우며 패키지 파일은 그대로 남는다. 복사본은 삭제하지 않고
`<FreeCAD>\RotorDyn_uninstalled_<시각>`으로 옮긴다. 정션을 손으로 지울 때는 `cmd /c rmdir`만 쓴다. `Remove-Item -Recurse`는
정션을 따라가 원본 파일을 지울 수 있다.

## 6. 작업대의 처음 실행

`<FreeCAD>\bin\freecad.exe`를 실행하고 작업대 목록에서 "RotorDyn"을 고른다. "RotorDyn > Load example: T700-class turboshaft
(3-D structure)" 또는 `examples\t700\t700.FCStd`로 시작한다. "RotorDyn > Save input deck"은 문서의 덱을 저장하며, 이 덱은
FreeCAD 없이 2절의 방법으로 실행된다.

## 7. 스레드 설정

해석 프로그램의 스레드 수는 `-j`로 정한다. 스레드 수는 계산 시간에만 영향을 주며 결과는 같다. 작업대는 시작할 때
`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`가 비어 있으면 4로 둔다.

CalculiX(유한요소 변환)의 스레드 수는 환경 변수 `RD_CCX_THREADS`(기본 4)와 FreeCAD 사용자 설정
`Mod/Fem/Ccx/AnalysisNumCPUs`로 정한다. 사용자 설정은 FreeCAD의 Edit > Preferences > FEM > CalculiX에서 바꾸거나, Python
콘솔에서 다음 한 줄로 바꾼다.

```
App.ParamGet("User parameter:BaseApp/Preferences/Mod/Fem/Ccx").SetInt("AnalysisNumCPUs", 4)
```

유한요소 변환은 메시 절점 수가 300,000개를 넘으면 CalculiX를 실행하지 않는다(변환 패널의 "max nodes", 환경 변수
`RD_FEM_MAX_NODES`, 0이면 제한 없음). FreeCAD 1.1.4에 든 CalculiX 2.22는 376,342절점 메시에서 아무 메시지 없이 비정상
종료하고, 301,866절점 메시까지는 푼다.

## 8. 설치 확인

예제 하나가 실행되면 해석 프로그램은 쓸 수 있는 상태이다. 아래의 시험은 모든 예제의 값과 작업대를 확인할 때 쓰는 선택
사항이며, FreeCAD에 든 Python으로 실행한다. 결과는 `tests\out\package_tests.json`에 모인다.

```
<FreeCAD>\bin\python.exe tests\run_package_tests.py --freecad "<FreeCAD>"
```

단계 이름을 명령줄에 주면 그 단계만 실행한다. `decks`, `page`, `words`는 FreeCAD 없이 다른 Python(3.9 이상)으로도
실행된다.

| 단계 | 내용 | 시간 |
|---|---|---|
| `decks` | 예제 덱 32개와 이름이 한글인 덱 하나를 계산하여 저장된 값과 비교 | 3.5분 |
| `page` | 프로그램의 화면: 예제 목록, 입력값의 검사, 실행, 보고서 | 3초 |
| `words` | 언어 모델이 든 패키지만: 말로 한 요청 하나와 답의 값 검사. 화면의 목록에 대화 하나가 남는다 | 1분 |
| `headless` | 창 없이 실행하는 작업대 시험 6개 | 2.5분 |
| `convert` | 지지부 변환기의 시험 3개 (작은 CalculiX 계산 포함) | 3분 |
| `gui` | FreeCAD 창을 여는 작업대 시험 3개 | 3.5분 |

`--fem`을 주면 `gui` 단계에 스쿼럴 케이지와 사용자 솔리드의 유한요소 변환을 더한다(14분). 시간은 Intel Core i9-13900KF
컴퓨터에서 잰 값이다. FreeCAD에 다른 판의 작업대가 설치되어 있으면 시험은 시작하지 않고 그 폴더를 알려 준다. 시험은
FreeCAD 사용자 설정의 복사본을 써서 원래 설정을 바꾸지 않는다. GUI 시험은 FreeCAD 창을 띄우고 끝나면 닫는다.

## 9. 소스에서 빌드

`rotordyn`의 빌드에는 C++17 컴파일러만 필요하다. Eigen은 `cpp\third_party`에 들어 있다. Windows에서는 MSYS2의 UCRT64
환경(g++)에서 다음을 실행한다. 실행 파일은 `cpp/build/rotordyn.exe`이고, 작업대는 패키지의 `bin\` 다음으로 이 폴더를 찾는다.

```
cd cpp
./build.sh -j 8           # 프로그램과 시험 프로그램
./build.sh -j 8 check     # 시험 실행
```

GNU 어셈블러와 링커는 경로에 Windows의 코드 페이지에 없는 글자가 있는 파일을 열지 못한다. 그런 글자가 없는 폴더에서
빌드한다.

## 10. 환경 변수

환경 변수는 모두 선택 사항이다.

| 환경 변수 | 용도 |
|---|---|
| `RD_ROTORDYN_EXE` | 작업대가 쓸 해석 프로그램 (기본: 설정 창의 경로, 패키지의 `bin\`, `cpp\build\`) |
| `RDSTUDIO_ROOT` | 패키지의 최상위 폴더 (작업대와 시험은 보통 스스로 찾는다) |
| `RD_RUNS_DIR` | 해석 실행 폴더의 위치 (기본 `<패키지>\runs`) |
| `RD_GASPATH_DIR` | 엔진 파일이 있는 가스 경로 폴더 (기본 `<패키지>\gaspath`) |
| `RD_CCX` | 유한요소 변환에 쓸 `ccx.exe` (기본: FreeCAD에 든 것) |
| `RD_CCX_THREADS` | CalculiX 스레드 수 |
| `RD_FEM_MAX_NODES` | 유한요소 메시의 절점 수 제한 (기본 300000, 0이면 제한 없음) |
| `RD_FREECAD_BIN` | 변환기 시험이 쓸 `<FreeCAD>\bin` (기본: 실행 중인 Python의 폴더) |
| `RD_TEST_OUT` | 시험을 하나씩 실행할 때의 결과 폴더 |
