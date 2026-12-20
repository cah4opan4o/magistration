# Папка результатов

> [Проверка после аудита](../проверка.md). Ранее опубликованные таблицы и выводы относятся к исходной версии eb60e4b. Для новых сравнений используйте контрольный прогон из 20 реализаций.


Численные таблицы, полученные калибровочными прогонами `matlab -batch`.

| Файл | Содержимое |
|------|------------|
| `этап7_сводное_сравнение.txt` | Полный отпечаток `run_stage7` (все 4 раздела: [A] сводная NMSE/BER, [B] ICI-пола, [C] параметрика по fD, [D] чек-лист) |
| `сводка_этапов_0_6.md` | Ключевые числа Этапов 4, 5, 6 |
| `nmse_snr.csv` / `nmse_snr.mat` | NMSE(SNR) всех методов, Es/N0 = −11:2:15 дБ (прогон `run_stage7('snrDbGrid', -11:2:15)`) |
| `NMSE_по_SNR_все_методы.png` | График кривых NMSE(SNR) всех методов (диапазон −11…15 дБ) |

Для полного воспроизведения:

```matlab
matlab -batch "addpath(genpath('...\code-matlab')); run_stage4;"
matlab -batch "addpath(genpath('...\code-matlab')); run_stage5;"
matlab -batch "addpath(genpath('...\code-matlab')); run_stage6;"
matlab -batch "addpath(genpath('...\code-matlab')); run_stage7;"
```