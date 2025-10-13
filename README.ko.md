# Potts 모델 시뮬레이션

Metropolis 알고리즘을 사용한 1D, 2D, 3D q-상태 Potts 모델의 Monte Carlo 시뮬레이션입니다.

## 개요

Potts 모델은 각 스핀이 두 가지가 아닌 **q**개의 이산 상태(s = 1, 2, ..., q)를 가질 수 있는 Ising 모델의 일반화입니다. 상전이, 입자 성장, 다성분 시스템 연구에 사용됩니다.

### 해밀토니안

```
H = -J Σ δ(s_i, s_j)
```

여기서 δ는 Kronecker delta입니다 (상태가 같으면 1, 다르면 0).

### 주요 특징

- **q = 2**: Ising 모델과 동일
- **q = 3**: 3-상태 Potts (삼중점 시스템)
- **q = 4**: 4-상태 Potts (표면 흡착)
- **더 큰 q**: 1차 상전이

## 구현

- **potts1d.c**: 1D Potts 모델 (T > 0에서 상전이 없음)
- **potts2d.c**: 주기적 경계 조건을 가진 2D Potts 모델
- **potts3d.c**: 주기적 경계 조건을 가진 3D Potts 모델
- **potts2d_fss.c**: 2D 유한 크기 스케일링 분석
- **potts3d_fss.c**: 3D 유한 크기 스케일링 분석

## 임계 온도 (q=3)

| 차원 | T_c (q=3) | 전이 유형 |
|------|-----------|----------|
| 1D | 0 | 없음 |
| 2D | ~1.005 | 연속 |
| 3D | ~1.816 | 1차 |

## 컴파일

```bash
gcc -o potts1d potts1d.c -lm
gcc -o potts2d potts2d.c -lm
gcc -o potts3d potts3d.c -lm
gcc -o potts2d_fss potts2d_fss.c -lm
gcc -o potts3d_fss potts3d_fss.c -lm
```

## 사용법

```bash
# N=100 스핀, q=3 상태를 가진 1D 시뮬레이션
./potts1d 100 3

# 100×100 격자, q=3 상태를 가진 2D 시뮬레이션
./potts2d 100 3

# 20×20×20 격자, q=3 상태를 가진 3D 시뮬레이션
./potts3d 20 3

# FSS 분석 (표준 출력으로 출력)
./potts2d_fss 3 > fss_data_q3.txt
./potts3d_fss 3 > fss_data_3d_q3.txt
```

## 출력 형식

탭으로 구분된 값:
```
Temperature  Magnetization  Energy  Susceptibility  Heat_Capacity  [Binder_Cumulant]
```

## 시각화

```bash
python3 plot_potts.py fss_data_q3.txt 3
```

## 시뮬레이션 결과

### 2D Potts 모델 (q=3)

2D q=3 Potts 모델은 T_c ≈ 1.005에서 연속(2차) 상전이를 보입니다.

#### Binder Cumulant 분석

![2D Binder Cumulant](binder_crossing_potts_2d.png)

Binder cumulant U_L = 1 - ⟨M⁴⟩/(3⟨M²⟩²)는 서로 다른 시스템 크기(L = 8, 16, 24, 32, 48, 64)에 대해 임계 온도에서 특징적인 교차 행동을 보입니다. 곡선들이 T_c에서 수렴하여 상전이를 정확하게 찾는 방법을 제공합니다. 확대된 뷰는 이론적 예측과 일치하는 T ≈ 1.0-1.1 근처의 교차점을 명확하게 보여줍니다.

#### 완전한 FSS 분석

![2D FSS 완전 분석](fss_complete_potts_2d.png)

**왼쪽 위 - 자화(질서 매개변수):** 정렬된(높은 M) 상에서 무질서한(낮은 M) 상으로의 전이를 보여줍니다. 더 큰 시스템은 더 날카로운 전이를 보이며, 열역학적 극한에서 계단 함수로 수렴합니다.

**오른쪽 위 - 스핀당 에너지:** 저에너지 정렬 상태에서 고에너지 무질서 상태로의 부드러운 증가. 연속적인 특성은 2차 상전이를 나타냅니다.

**왼쪽 아래 - 자기 감수율 χ:** T_c 근처에서 시스템 크기에 따라 증가하는 날카로운 피크(χ_max ∝ L^(γ/ν)). 피크 위치가 L이 증가함에 따라 T_c로 이동하며, 이는 유한 크기 스케일링의 특징입니다.

**오른쪽 아래 - 열용량 C:** 감수율과 유사한 행동을 보이며, 시스템 크기가 증가함에 따라 피크가 날카로워지고 커집니다. 이는 임계점에서 강한 열 요동을 나타냅니다.

### 3D Potts 모델 (q=3)

3D q=3 Potts 모델은 T_c ≈ 1.816에서 1차(불연속) 상전이를 보입니다.

#### Binder Cumulant 분석

![3D Binder Cumulant](binder_crossing_potts_3d.png)

1차 전이의 경우, Binder cumulant는 여전히 교차 행동을 보이지만 연속 전이보다 덜 날카롭습니다. 시스템 크기 L = 4, 6, 8, 10, 12는 T ≈ 1.8-2.0 근처에서 수렴하는 곡선을 보여줍니다. 교차가 더 넓은 것은 1차 전이의 특징인 정렬된 상과 무질서한 상의 공존 때문입니다.

#### 완전한 FSS 분석

![3D FSS 완전 분석](fss_complete_potts_3d.png)

**왼쪽 위 - 자화:** 2D에 비해 더 가파른 하락을 보이며, 1차 전이의 특징입니다. 전이 영역에서 유한 크기 의존성이 적습니다.

**오른쪽 위 - 스핀당 에너지:** 2D에 비해 더 급격한 변화를 보이며, 1차 전이와 관련된 잠열을 반영합니다. 서로 다른 크기의 에너지 곡선이 더 분리되어 있습니다.

**왼쪽 아래 - 자기 감수율 χ:** 2D 연속 전이에 비해 피크가 덜 두드러지고 더 넓습니다. 피크 높이 스케일링이 연속 전이와 다릅니다.

**오른쪽 아래 - 열용량 C:** 감수율과 유사한 행동을 보이며, 더 넓은 피크를 가집니다. 1차 전이에서 C 피크는 임계 요동이 아닌 잠열 요동과 관련이 있습니다.

## 물리학 노트

- **질서 매개변수**: 다수 상태의 스핀 비율
- **q=2**: Ising 모델과 동일 (2D에서 연속 전이)
- **q>4 (2D)** 또는 **q≥3 (3D)**: 1차 상전이 (불연속)
- **Binder Cumulant**: 연속 전이에서 T_c에서 교차를 보임

## 참고문헌

- R.B. Potts, "Some generalized order-disorder transformations", Proc. Cambridge Phil. Soc. 48, 106 (1952)
- F.Y. Wu, "The Potts model", Rev. Mod. Phys. 54, 235 (1982)
