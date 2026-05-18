#include <stdint.h>

// ---------------------------------------------------------
// MACROS E CONFIGURAÇÕES DE PONTO FIXO
// ---------------------------------------------------------
#define Q_SHIFT 14   // Utilização de Q14 para evitar overflow no a1
#define FLOAT_TO_FIXED(x) ((int16_t)((x) * (1 << Q_SHIFT)))
#define MULT_FIXED(a, b)  ((int16_t)(((int32_t)(a) * (b)) >> Q_SHIFT))

#define M 32         // Fator de dizimação do filtro CIC
#define LUT_SIZE 256 // Tamanho da Tabela de Pesquisa (Look-up Table) para o NCO

// Tabela LUT para o NCO (Deves inicializar com a onda sinusoidal algures no teu main)
extern int16_t sine_lut[LUT_SIZE]; 

// ---------------------------------------------------------
// VARIÁVEIS DE ESTADO DO SISTEMA (Globais/Estáticas)
// ---------------------------------------------------------

// 1. Filtro Passa-Banda (Direct Form I)
static int16_t x_n1 = 0, x_n2 = 0;
static int16_t y_n1 = 0, y_n2 = 0;
// Coeficientes calculados offline (exceto a1)
static int16_t b0, b2, a2, K_B; 
static int16_t a1; // Atualizado dinamicamente

// 2. DPLL (Phase Detector + Loop Filter + NCO)
static int16_t e_n1 = 0;       // Variável de estado do filtro do DPLL
static uint16_t nco_phase = 0; // Acumulador de fase do NCO
static int16_t alpha_lf;       // Coeficiente do filtro IIR passa-baixo do DPLL
static int16_t one_minus_alpha; 
static int16_t K0;             // Ganho do NCO
static uint16_t base_phase_inc;// Incremento de fase para a free-running frequency

// 3. Filtro CIC (Pós-Deteção e Dizimação)
static int32_t cic_integrator = 0;
static int32_t cic_delay = 0;
static int decimation_counter = 0;

// ---------------------------------------------------------
// FUNÇÃO DE INICIALIZAÇÃO (Chamar no main antes do ciclo)
// ---------------------------------------------------------
void init_tracking_filter() {
    // Nota: Valores fictícios. Deves substituir pelos teus cálculos rigorosos em Q14.
    K_B = FLOAT_TO_FIXED(0.927); 
    b0  = FLOAT_TO_FIXED(0.073);
    b2  = FLOAT_TO_FIXED(-0.073);
    a2  = FLOAT_TO_FIXED(-0.854);
    a1  = FLOAT_TO_FIXED(0.0); // O DPLL controlará isto

    // DPLL Loop Filter (fc = 100Hz)
    alpha_lf = FLOAT_TO_FIXED(0.962); 
    one_minus_alpha = FLOAT_TO_FIXED(1.0 - 0.962);
    
    // NCO
    K0 = FLOAT_TO_FIXED(0.25); // Exemplo de ganho a ajustar iterativamente
    base_phase_inc = 16384;    // Exemplo: incremento para a frequência central
}

// ---------------------------------------------------------
// FUNÇÃO PRINCIPAL DE PROCESSAMENTO DA AMOSTRA
// ---------------------------------------------------------
int16_t process_sample(int16_t x_n) {
    
    // =========================================================
    // BLOCO 1: NCO (Numerically Controlled Oscillator)[cite: 4]
    // =========================================================
    // O acumulador de fase dita o índice na LUT. Shift para casar com LUT_SIZE.
    uint8_t lut_index = (nco_phase >> 8) & 0xFF; 
    int16_t x_o_n = sine_lut[lut_index];

    // =========================================================
    // BLOCO 2: Detetor de Fase DPLL (Multiplicador)[cite: 4]
    // =========================================================
    int16_t x_D_n = MULT_FIXED(x_n, x_o_n);

    // =========================================================
    // BLOCO 3: DPLL Loop Filter (Passa-Baixo de 1ª ordem)[cite: 4]
    // e(n) = alpha * e(n-1) + (1 - alpha) * x_D(n)
    // =========================================================
    int32_t acc_lf = (int32_t)alpha_lf * e_n1 + (int32_t)one_minus_alpha * x_D_n;
    int16_t e_n = (int16_t)(acc_lf >> Q_SHIFT);
    e_n1 = e_n; // Atualizar o estado do filtro

    // =========================================================
    // BLOCO 4: Atualização de Frequência do NCO[cite: 4]
    // =========================================================
    int16_t freq_control = MULT_FIXED(K0, e_n);
    uint16_t phase_increment = base_phase_inc + freq_control; 
    nco_phase += phase_increment;

    // =========================================================
    // BLOCO 5: Pós-Deteção - Filtro CIC e Dizimação[cite: 4]
    // Estrutura eficiente: Integrador (taxa fs) -> Dizimação -> Comb (taxa fs/M)[cite: 6]
    // =========================================================
    cic_integrator += e_n; // Integrador clássico
    
    decimation_counter++;
    if (decimation_counter >= M) {
        decimation_counter = 0; // Trigger da Dizimação
        
        // Comb section opera apenas M vezes mais lento[cite: 4]
        int32_t cic_comb_out = cic_integrator - cic_delay;
        cic_delay = cic_integrator; // Atualizar registo do Comb
        
        // Ajuste de escala do CIC (compensação de ganho para não saturar e_f_m)
        int16_t e_f_m = (int16_t)(cic_comb_out >> 5); // Shift de teste (ajustar no laboratório)
        
        // BLOCO 6: Controlo da Frequência do Filtro Passa-Banda[cite: 4]
        // Aproximação linear: K_f ≈ -(PI/2) * e_f(n)[cite: 4]
        int16_t pi_over_2 = FLOAT_TO_FIXED(1.5708);
        int16_t K_f = -MULT_FIXED(pi_over_2, e_f_m);
        
        // a1 = 2 * Kf * KB[cite: 4]
        int16_t temp = MULT_FIXED(K_f, K_B);
        a1 = (int16_t)(((int32_t)temp * FLOAT_TO_FIXED(2.0)) >> Q_SHIFT);
    }

    // =========================================================
    // BLOCO 7: Filtro Passa-Banda (Direct Form I)[cite: 4]
    // y(n) = a1*y(n-1) + a2*y(n-2) + b0*x(n) + b1*x(n-1) + b2*x(n-2)[cite: 4]
    // Lembrete: b1 = 0[cite: 4]
    // =========================================================
    int32_t acc_bpf = 0;
    acc_bpf += (int32_t)b0 * x_n;
    acc_bpf += (int32_t)b2 * x_n2;
    acc_bpf += (int32_t)a1 * y_n1;
    acc_bpf += (int32_t)a2 * y_n2;

    int16_t y_n = (int16_t)(acc_bpf >> Q_SHIFT);

    // Atualização das linhas de atraso (sempre da memória mais antiga para a mais recente)
    x_n2 = x_n1;
    x_n1 = x_n;
    y_n2 = y_n1;
    y_n1 = y_n;

    // Retorna a amostra limpa (sinal rastreado e filtrado)
    return y_n;
}