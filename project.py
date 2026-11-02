# library imports
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import math

# parameters 
TAU_V = 10
TAU_M = 10
X = 10.8*3600 #units are seconds
MU = 0.001*3600 #units are seconds

V_VM = -1.9
V_MV = -1.9
V_VC = -6.3
V_VH = 0.19


Q_MAX = 100
SIGMA = 3
THETA = 10



# definitions 
class Model: 
    def __init__(self, step_size = 0.1, initial_state = (0.0, -10.0, 10.0)):
        self.V_v = initial_state[0]
        self.V_m = initial_state[1]
        self.H = initial_state[2]
        self.time = 0.0
        self.step_size = step_size
        self.history = [self.get_state()] # state matrix to store the history of the model states

       
    def update(self):
        dV_v =  self.update_v()
        dV_m = self.update_m()
        dH = self.update_h()

        self.V_v += dV_v *self.step_size
        self.V_m += dV_m *self.step_size
        self.H += dH *self.step_size
        self.time += self.step_size
        self.history.append(self.get_state())

    def update_v(self):
        # update function for V_v
        return (-self.V_v + V_VM * self.get_firing_rate(self.V_m) + self.D())/TAU_V
    
    def update_m(self):
        # update function for V_m
        return (-self.V_m + V_MV * self.get_firing_rate(self.V_v) + self.A())/TAU_M

    def update_h(self):
        # update function for H
        return  (-self.H + MU*self.get_firing_rate(self.V_m))/X

    def A(self):
        return 1
    
    def C(self):
        return (1 + math.cos(2 * math.pi*self.time / (24*3600)))/2 #time is in seconds 

    def D(self):
        return V_VC * self.C() + V_VH * self.H

    def get_firing_rate(self, voltage):
        # firing rate function based on voltage
        return Q_MAX / (1 + math.exp((THETA - voltage) / SIGMA))

    def get_state(self):
        return self.V_v, self.V_m, self.H

    def get_history(self):
        return self.history




# main function to run the simulation 
def main(steps=100, step_size=10): # step size needs to be under 20 seconds to comply with the stability condition of the Euler method used 
      # run the simulation for a specified number of steps
    model = Model(step_size=step_size)
    steps = int(72 * 3600 / step_size)  # 72 hours
    for step in range(steps):
        model.update()

    model_states = model.get_history()
    time_vector = [step * step_size / 3600 for step in range(steps+1)]  # time in hours

    #plot model evolution over time in separate subplots and with hour labels on the x-axis
    v_v, v_m, h = zip(*model_states)
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 8))

    def set_voltage_axis(axis, values):
        lower = 5 * math.floor(min(values) / 5)
        upper = 5 * math.ceil(max(values) / 5)
        if lower == upper:
            lower -= 5
            upper += 5
        axis.set_ylim(lower, upper)
        axis.yaxis.set_major_locator(MultipleLocator(5))

    ax1.plot(time_vector, v_m, label='V_m')
    ax1.set_xlabel('Time (hours)')
    ax1.set_ylabel('Voltage (V_m)')
    ax1.legend()
    ax1.xaxis.set_major_locator(MultipleLocator(12))
    set_voltage_axis(ax1, v_m)

    ax2.plot(time_vector, v_v, label='V_v')
    ax2.set_xlabel('Time (hours)')
    ax2.set_ylabel('Voltage (V_v)')
    ax2.legend()
    ax2.xaxis.set_major_locator(MultipleLocator(12))
    set_voltage_axis(ax2, v_v)

    ax3.plot(time_vector, h, label='H')
    ax3.set_xlabel('Time (hours)')
    ax3.set_ylabel('State')
    ax3.legend()
    ax3.xaxis.set_major_locator(MultipleLocator(12))
    h_min, h_max = min(h), max(h)
    h_padding = max(5, 0.2 * (h_max - h_min))
    ax3.set_ylim(h_min - h_padding, h_max + h_padding)
    ax3.yaxis.set_major_locator(MultipleLocator(5))

    plt.tight_layout()
    plt.show()




if __name__ == "__main__":
    # call the main function to run the simulation
    main()