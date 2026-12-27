# Analysis in words

The page of the program accepts a request in words: the parts, their data and the values that are wanted. A language
model on the same computer writes the input deck, `rotordyn` checks and runs it, and the model writes the answer from
the result files. The program computes every result; the language model computes none.

This function is optional. It appears in the page when the folder `llm` of the package holds a language model, and it
needs no internet, no account and no key. The analyses and the examples run without it.

## 1. Installation

```
RotorDyn Studio.exe
bin/  cpp/  gaspath/  ...
llm/
    bin/          llama-server.exe with its libraries (llama.cpp)
    model/        the language model, one or more .gguf files
    licenses/     license texts of both
    options.txt   further options of llama-server (optional)
```

A package with these files works on a computer without internet. Copy the whole folder of the package to that computer,
for example with an external drive, and start `RotorDyn Studio.exe` there. Nothing is installed or downloaded. The drive
needs a file system for files above 4 GB (exFAT or NTFS).

| Part | Version | Size |
|---|---|---|
| Program that runs the model | llama.cpp b13721 for Windows, with the libraries for NVIDIA cards (CUDA 13.5), for other cards (Vulkan) and for processors | 0.8 GB |
| Language model | Qwen4-35B-A3B, 4-bit quantization UD-Q4_K_M, Apache-2.0 | 35.2 GB |

The package of the GitHub release has no folder `llm`, because the model is larger than the files that a release can
hold. To add the folder on a computer with internet:

1. Unpack files of the release b13721 of llama.cpp (https://github.com/ggml-org/llama.cpp/releases/tag/b13721) into
   `llm/bin`: `llama-b13721-bin-win-vulkan-x64.zip`, or for an NVIDIA card `llama-b13721-bin-win-cuda-13.5-x64.zip` and
   `cudart-llama-bin-win-cuda-13.5-x64.zip`.
2. Put the two files `Qwen4-35B-A3B-UD-Q4_K_M-*.gguf` of https://huggingface.co/unsloth/Qwen4-35B-A3B-GGUF into
   `llm/model`.
3. `llama-server` needs the Visual C++ runtime of Microsoft (`vc_redist.x64.exe`), which many computers have. For a
   computer without it, put `msvcp140.dll`, `vcruntime140.dll` and `vcruntime140_1.dll` into `llm/bin`.
4. Start the program again. The page now has the button **New request**.

## 2. Computer

The program asks `llama-server` for the devices and uses the first of these ways that starts: an NVIDIA card with CUDA
(driver 580 or later), any card with Vulkan, the processor. The page names the device that computes. The table gives the
values of one computer (Intel Core i9-13900KF, 128 GB of memory, GeForce RTX 4070 Ti with 12 GB, NVMe drive). The
time per request is that of three requests with one run each: critical speeds and unbalance response of a rotor, the
same with two disks, and a fuel step of the T700 example.

| Way | Model ready after | Text read, written [tokens/s] | Time per request |
|---|---|---|---|
| NVIDIA card with CUDA | 20 s | 2,670, 66 | 29 to 40 s |
| the same card with Vulkan | 41 s | 730, 34 | 46 to 59 s |
| processor | 164 s | 89, 12 | 140 to 220 s |

With CUDA, half of the 162 requests of the test described below were answered within 1 minute and nine of ten within
3 minutes; the longest took 19 minutes. The requests that need functions without an example of their own take longest,
because the model then reads the input description several times.

The model reads the instructions of the program before it is ready, which takes 150 s of the 164 s on the processor. The
first start after the computer was switched on takes longer, because the files are read from the drive: 28 s with CUDA
on this computer.

The model and one conversation need approximately 28 GB, divided between the memory of the graphics card and the main
memory. A further part of the model, 11.5 GB, stays in its file and is read when it is needed. A graphics card with
8 GB or more, 32 GB of main memory and an SSD for the folder are recommended. With less memory, parts of the model are
read from the drive again and again, and an answer can take very long; the page gives a warning in this case.

The model is loaded when the user starts to write a request. Its memory is free again 15 minutes after the last answer
or when the page is closed. If the page is closed while the model works on a request, this work ends after 30 seconds.
The conversation is stored after each step and can be continued with a further message. If `llama-server` ends by itself
in the middle of a request, the program starts it again and goes on with the request, twice at most. The second time it
uses less graphics memory or another device.

## 3. Use

1. Press **New request**, describe the analysis, and press Enter. The request can be in Korean, English or another
   language that the model knows.
2. The page shows what the program does: the deck is written, checked and run. **Stop** ends the work.
3. The answer appears with the picture of the model, the values of the analysis and all graphs of the run.
4. Further messages change a value, add a case or ask for another result: "And with a bearing stiffness of 1e7 N/m?"

**Change in words**, a button at each example, model and result, starts a request about the open deck.

A good request names the dimensions of the shafts, the disks with their mass and inertia or their dimensions, the
positions and coefficients of the bearings, the range of speeds, and the values that are wanted. An example:

> A steel shaft (diameter 40 mm, length 900 mm) turns in two bearings, 50 mm from each end, each with a stiffness of
> 5e7 N/m and a damping of 2000 N s/m. A steel disk (diameter 250 mm, width 30 mm, eccentricity 20 µm) is in the
> middle. What are the critical speeds up to 12,000 rpm and the largest amplitude of the disk?

If main data are absent or contradict each other, the answer is a question with proposals.

A request can concern any analysis of the program. What the model reads before it writes the deck depends on the kind:

| Request | Basis of the deck |
|---|---|
| Critical speeds, unbalance response, stability, squeeze-film dampers and run-ups of rotors; torsion of drive trains; vibration of beams | instructions that the model always has |
| The engines TPE331, T700 and P400 with their thermal bow, the airplane, a rotor given by its outline | the example of the package, whose inputs and parts are changed |
| Loads on structures, mechanisms, the start of a machine, the tooth force of a gear pair, planetary gears, rotating blades, propellers, wings, helicopter rotors, engine performance, thermal bow of a rotor | the basic example of this function (`cpp/examples/basic_*.rdk`) |
| Everything else | the sections of the input manual, `INPUT.md` |

A request about an example can also change a part of its model or add one: "The T700 example with a mass of 5 kg for
the second turbine disk of the gas generator". The answer then has a copy of the example with this change.

A data file of your own, such as an airfoil table, is put into the folder `my_decks` and named in the request.

A deck of `my_decks` can be the pattern of a request that names it: "Take my deck `test_rig`, with a middle disk of
8 kg", or "Write a deck like `test_rig` for a shaft with three bearings". Models that you have checked once are reused
in this way, and the language model needs no training for them. To store the deck of an answer in this folder, press
**Open inputs and results** and then **Save as my model**.

## 4. Values and checks

The card of each run lists the values of the deck in five groups:

| Group | Meaning |
|---|---|
| Your values | numbers of the request |
| Assumed values | numbers that the model has chosen, each with its reason |
| Computed values | values that the deck computes from the others, each with its formula: a dimension that fits a given inertia, a center distance |
| Values of the example | inputs of an example that the request does not name, and data that the model takes from an example that it has read |
| Settings of the analysis | numbers of speeds, element lengths, time steps |

The program enforces this list with checks that do not depend on the language model:

- A deck runs only if each of its values has a mark, if every value with the mark of the user stands in the messages of
  the user, and if no datum of the machine, such as a dimension, a mass, a stiffness, a speed or a load, is hidden in
  the text of the deck. A value may also be given relative to the value of the example or of the last run: twice the
  gain, 20 % more damping.
- A deck does not run if it uses a value in rpm, mm, GPa or another unit without the conversion to the units of the
  deck (m, kg, s, N, rad). The message to the model names the value, its line and the conversion. A unit that the
  program does not know goes back once, because its conversion cannot be checked.
- In a copy of an example or of your own deck, the same rules hold for everything that the model changes or adds.
- A value whose unit is not that of the request, such as 40 m for 40 mm, goes back to the model once. The same holds
  for a value whose unit is of another kind than its keyword takes, such as a coefficient in N in the place of a
  stiffness in N/m, and for a formula whose unit is not that of its mark, such as a weight in kgf that is multiplied by
  9.80665 and named a mass.
- A deck does not run if the unit that it gives to a result does not fit the column of the result, such as a speed of
  an engine in rad/s that the deck names rpm. The message gives the factor. The same warning appears in the report of
  a run.
- An error of the deck goes back to the model with the number of the line, and the model corrects the deck. A warning
  of the model of the machine, such as a bearing whose two sides lie at different positions, a centering spring that
  stands in two links, a torque on a shaft whose rotation is prescribed, initial speeds that do not fit together, or a
  value that nothing in the deck uses, goes back once as well.
- If a deck has wings and rotors at different places along their flight, the model gets a list of these places from the
  front to the rear, which shows a tail on the wrong side of its wing. For a thermal model it gets the names of the
  disks whose metal takes part in the heat transfer.
- Labels, reasons and the title of a deck, and the answer, are sent back if they are in another language than the
  request or have words of another language, an answer twice at most.
- Numbers of the request that do not appear in the deck stop the run once: the model corrects the deck, asks the user
  which of two contradicting values is right, or confirms that the deck does not need them.
- Numbers of the answer that stand neither in the request nor in the results are sent back once; if they remain, the
  page names them below the answer. A result in another unit and a value computed from results that stand near it in the
  answer, such as a sum or a resultant, are accepted. In a test with random numbers this check found 87 to 96 % of the
  invented numbers in answers with up to ten results, and 77 to 85 % in answers with thirty. If no analysis was run, the
  page says so below the answer and names its numbers as proposals.
- A result with its value in a second unit, such as 0.25 kg/s (900 kg/h), is sent back once if the two values differ; if
  they still differ, the page names them below the answer.
- An answer that shows a deck in place of results is sent back.
- Warnings of the analysis, such as a resonance peak between two speeds of the list, a largest value that is that of
  the start of the analysis, a very weak instability, a deflection beyond the linear model, engine states outside the
  maps of the components, or frequencies computed without the loads that stiffen the machine, are passed to the model.

Two things are left to the user: whether the model of the machine is the intended one, and whether the assumed values
are acceptable. The picture and the card show both. **Open inputs and results** opens the deck of the run, which can
be changed and stored like any other deck.

## 5. Reliability

The answers to 162 requests in Korean and English were compared with values of hand-written decks or of closed
solutions. An answer counts as right if every value that the request asks for lies within 1 % of its reference (2 to
5 % for run-ups, vortex wakes, thermal bows and a few results that the request does not fix more closely) and, if data
are absent or contradict each other, if the model asks.

| Kind of request | Requests | Right | Median time |
|---|---|---|---|
| Rotors: critical speeds, unbalance, stability, run-up | 25 | 25 | 49 s |
| Torsion of drive trains, vibration of beams | 8 | 8 | 77 s |
| Examples of the engines with other values | 16 | 16 | 57 s |
| Functions with a basic example | 17 | 16 | 64 s |
| Examples with changed parts | 3 | 3 | 65 s |
| Parameter studies | 4 | 4 | 73 s |
| Data files and decks of the user | 3 | 3 | 55 s |
| Functions that only the manual describes | 33 | 31 | 83 s |
| Absent or contradictory data, questions | 9 | 9 | 10 s |
| Generated requests: other machines and words for eleven of the functions above | 44 | 42 | 49 s |
| All | 162 | 157 | 55 s |

The five wrong answers of the table led to corrections of the program, its examples and its messages. Asked again with
the corrected program, these requests and similar ones were answered right in 57 of 58 cases. The wrong one gave a
speed in rad/s as rpm, and the program now compares the unit of every result with the unit of its column. After the
last correction, 24 of the requests of the table were drawn at random and asked once more, and all answers were right.

The instructions and the checks were also improved with the wrong answers of earlier versions, so that the table alone
overstates the share for a request that was never seen before. 83 of the requests were written after such
improvements, and 80 of them were answered right the first time. The share can be lower for other machines and for
functions that the table does not name.

The checks of section 4 do not find every error. These occurred in the tests:

- a part at a wrong position, inside its shaft or in front of the wing that it belongs behind
- an addition that the request does not name, for example the heat capacity of a disk
- a support that holds a motion which it should leave free, or the reverse
- a fixed speed in the place of a shaft that a given torque drives
- the major axis of an orbit in the place of the amplitude in one direction
- a value of one part under the name of another part
- a mode or a small peak that is absent from a list
- disks and a plain shaft in the place of the outline of a rotor, whose hubs also stiffen it
- a choice between two contradicting data without a question

Compare the picture and the values of the card with the machine, and the order of magnitude of the result with a simple
estimate, before a result is used. The same request can be answered right at one time and wrong at another.

## 6. Files and privacy

Conversations are stored in the folder `requests`, runs in `runs` and own decks in `my_decks`, beside the program (or
in `%LOCALAPPDATA%\RotorDynStudio` if the program cannot write there). Deleting a file of `requests` removes the
conversation from the list. `requests/language_model.log` is the log of `llama-server`.

`rotordyn` and `llama-server` listen on the address 127.0.0.1 alone, which other computers cannot reach. The program
starts `llama-server` with a random key and with the option `--offline`, which excludes downloads. The language model
has eight tools: write, change and run a deck, copy an example, and read results, the manual and the examples. It
cannot start other programs or open other files. A deck that it writes can use the files of the library, of the examples
and of `my_decks` by their names, and other files only if a message of the user names them.

## 7. Another model

Any model in the GGUF format works if its chat template supports tools. Put its files into `llm/model`, and only
those. The conversation needs a context of 65,536 tokens. A model with fewer parameters needs less memory and makes
more errors; the requests of section 5 are a suitable test.

`llm/options.txt` adds options of `llama-server`, one or more on a line, with comments after `#`:

```
--threads 8            # processor cores
--device Vulkan0       # this device alone; the names are in the log
```

`--device none` uses the processor alone. Compare both ways on a computer whose only graphics device is a part of the
processor. The program ends the reasoning of one reply after 6,000 tokens, with `--reasoning-budget 6000`; another value
replaces it. `--reasoning-effort low` asks this model for shorter reasoning. In the tests simple requests then took less
time, but difficult ones needed more attempts, so that all requests together took as long.
