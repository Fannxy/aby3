import psutil
import threading
import time
import json
import matplotlib
import matplotlib.pyplot as plt
matplotlib.use('Agg')
import os
import sys
import argparse
import numpy as np
import re


def _counter_values(counter):
    """Normalize psutil counter stored in JSON (list/tuple/dict)."""
    if counter is None:
        return None
    if isinstance(counter, dict):
        return (
            int(counter.get("bytes_sent", 0)),
            int(counter.get("bytes_recv", 0)),
            int(counter.get("dropin", counter.get("dropout", 0))),
        )
    if isinstance(counter, (list, tuple)) and len(counter) >= 2:
        drop = int(counter[6]) if len(counter) > 6 else 0
        return int(counter[0]), int(counter[1]), drop
    return None


def format_bytes(num_bytes):
    """Human-readable byte size."""
    value = float(num_bytes)
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if value < 1024.0 or unit == "TiB":
            if unit == "B":
                return f"{int(value)} {unit}"
            return f"{value:.3f} {unit}"
        value /= 1024.0
    return f"{value:.3f} TiB"


def get_network_totals(monitor_log):
    """
    Compute total traffic from cumulative interface counters in a monitor JSON.

    Returns dict with bytes_sent, bytes_recv, bytes_total, duration_sec, samples,
    or None if data is insufficient.
    """
    if not os.path.exists(monitor_log):
        return None

    with open(monitor_log, "r") as file:
        tmp_dict = json.load(file)

    network = tmp_dict.get("network", [])
    valid = []
    for time_stamp, counter in network:
        values = _counter_values(counter)
        if values is not None:
            valid.append((float(time_stamp), values))

    if len(valid) < 2:
        return None

    first_ts, first = valid[0]
    last_ts, last = valid[-1]
    bytes_sent = max(0, last[0] - first[0])
    bytes_recv = max(0, last[1] - first[1])
    drop_delta = max(0, last[2] - first[2])

    return {
        "monitor_log": monitor_log,
        "bytes_sent": bytes_sent,
        "bytes_recv": bytes_recv,
        "bytes_total": bytes_sent + bytes_recv,
        "dropin_delta": drop_delta,
        "duration_sec": max(0.0, last_ts - first_ts),
        "samples": len(valid),
    }


def aggregate_network_totals(monitor_logs):
    """Aggregate per-host monitor logs; sum send/recv across hosts."""
    per_host = []
    for monitor_log in monitor_logs:
        totals = get_network_totals(monitor_log)
        if totals is not None:
            per_host.append(totals)

    if not per_host:
        return None

    return {
        "hosts": len(per_host),
        "bytes_sent": sum(item["bytes_sent"] for item in per_host),
        "bytes_recv": sum(item["bytes_recv"] for item in per_host),
        "bytes_total": sum(item["bytes_total"] for item in per_host),
        "dropin_delta": sum(item["dropin_delta"] for item in per_host),
        "duration_sec": max(item["duration_sec"] for item in per_host),
        "per_host": per_host,
    }


def format_traffic_summary(aggregate, title="Network traffic summary"):
    """Format aggregate dict as plain text."""
    if aggregate is None:
        return f"{title}\n(no valid monitor data)\n"

    lines = [
        title,
        f"  hosts: {aggregate['hosts']}",
        f"  duration: {aggregate['duration_sec']:.3f} s",
        f"  total sent (all hosts): {format_bytes(aggregate['bytes_sent'])} ({aggregate['bytes_sent']} bytes)",
        f"  total recv (all hosts): {format_bytes(aggregate['bytes_recv'])} ({aggregate['bytes_recv']} bytes)",
        f"  total traffic (sent+recv): {format_bytes(aggregate['bytes_total'])} ({aggregate['bytes_total']} bytes)",
        f"  recv drop delta (all hosts): {aggregate['dropin_delta']}",
    ]
    for item in aggregate.get("per_host", []):
        host_name = os.path.basename(item["monitor_log"])
        lines.append(
            f"    {host_name}: sent={format_bytes(item['bytes_sent'])}, "
            f"recv={format_bytes(item['bytes_recv'])}, "
            f"total={format_bytes(item['bytes_total'])}"
        )
    return "\n".join(lines) + "\n"


def write_traffic_summary(monitor_log, summary_file=None):
    """Write single-host traffic summary; return totals dict."""
    totals = get_network_totals(monitor_log)
    if totals is None:
        return None

    aggregate = {
        "hosts": 1,
        "bytes_sent": totals["bytes_sent"],
        "bytes_recv": totals["bytes_recv"],
        "bytes_total": totals["bytes_total"],
        "dropin_delta": totals["dropin_delta"],
        "duration_sec": totals["duration_sec"],
        "per_host": [totals],
    }
    text = format_traffic_summary(aggregate, title=f"Traffic summary: {monitor_log}")

    if summary_file:
        summary_dir = os.path.dirname(summary_file)
        if summary_dir:
            os.makedirs(summary_dir, exist_ok=True)
        with open(summary_file, "w") as file:
            file.write(text)
        with open(summary_file.rsplit(".", 1)[0] + ".json", "w") as file:
            json.dump(aggregate, file, indent=2)

    return aggregate


def write_aggregate_traffic_summary(monitor_logs, summary_file, title="Network traffic summary"):
    """Aggregate multiple monitor JSON files and write text + JSON summary."""
    aggregate = aggregate_network_totals(monitor_logs)
    text = format_traffic_summary(aggregate, title=title)

    summary_dir = os.path.dirname(summary_file)
    if summary_dir:
        os.makedirs(summary_dir, exist_ok=True)

    with open(summary_file, "w") as file:
        file.write(text)

    json_path = summary_file.rsplit(".", 1)[0] + ".json"
    with open(json_path, "w") as file:
        json.dump(aggregate if aggregate is not None else {}, file, indent=2)

    return aggregate


def draw_usage_graph_core(usage_dict, graph_file_name):
    """
    Draw the usage graph.
    """
    plt.figure(figsize=(16, 4))
                
    plt.subplot(1, 4, 1)
    plt.plot(usage_dict["cpu"], label="cpu")
    plt.plot(usage_dict["user_cpu"], label="user")
    plt.plot(usage_dict["sys_cpu"], label="sys")
    print(f"stamps of cpu = {len(usage_dict['cpu'])}")
    plt.title("cpu usage")
    plt.xlabel("time")
    plt.ylabel("usage (%)")
    plt.legend()
    
    plt.subplot(1, 4, 2)
    plt.plot(usage_dict["memory"])
    print(f"stamps of memory = {len(usage_dict['memory'])}")
    plt.title("memory usage")
    plt.xlabel("time")
    plt.ylabel("usage (GB)")
    
    plt.subplot(1, 4, 3)
    plt.plot(usage_dict["network_send"], label="network send", alpha=0.7)
    plt.plot(usage_dict["network_recv"], label="network recv", alpha=0.7)
    print(f"stamps of network = {len(usage_dict['network_send'])}")
    plt.title("network usage")
    plt.xlabel("time")
    plt.ylabel("usage (Gb/s)")
    plt.legend()
    
    plt.subplot(1, 4, 4)
    plt.plot(usage_dict["recv_drop"], label="drop")
    plt.title("network recvdrop")
    plt.xlabel("time")
    plt.ylabel("drop rate")
    plt.legend()
    
    plt.tight_layout()
    print(graph_file_name)
    plt.savefig(graph_file_name, dpi=300)
    
    return


def draw_usage_graph(usage_dict, graph_file_name, time_stamp_dict=None):
    """
    Draw the usage graph.
    """
    
    if(time_stamp_dict == None):
        draw_usage_graph_core(usage_dict, graph_file_name)
        return
    
    plt.figure(figsize=(16, 4))
                
    plt.subplot(1, 4, 1)
    plt.plot(usage_dict["cpu"], label="cpu")
    plt.plot(usage_dict["user_cpu"], label="user")
    plt.plot(usage_dict["sys_cpu"], label="sys")
    print(f"stamps of cpu = {len(usage_dict['cpu'])}")
    plt.title("cpu usage")
    plt.xlabel("time")
    plt.ylabel("usage (%)")
    plt.legend()
    
    plt.subplot(1, 4, 2)
    plt.plot(usage_dict["memory"])
    print(f"stamps of memory = {len(usage_dict['memory'])}")
    plt.title("memory usage")
    plt.xlabel("time")
    plt.ylabel("usage (GB)")
    
    plt.subplot(1, 4, 3)
    plt.plot(usage_dict["network_send"], label="network send", alpha=0.7)
    plt.plot(usage_dict["network_recv"], label="network recv", alpha=0.7)
    
    colors = plt.cm.get_cmap('tab10').colors
    for i, key in enumerate(time_stamp_dict.keys()):
        start = time_stamp_dict[key]["start"]
        end = time_stamp_dict[key]["end"]
        start_index = np.searchsorted(usage_dict["time_stamp"], start)
        end_index = np.searchsorted(usage_dict["time_stamp"], end)
        color = colors[(i+5) % len(colors)]
        plt.axvline(x=start_index, color=color, label = key, alpha=0.7)
        plt.axvline(x=end_index, color=color, alpha=0.7)
    
    print(f"stamps of network = {len(usage_dict['network_send'])}")
    plt.title("network usage")
    plt.xlabel("time")
    plt.ylabel("usage (Gb/s)")
    plt.legend()
    
    plt.subplot(1, 4, 4)
    plt.plot(usage_dict["recv_drop"], label="drop")
    plt.title("network recvdrop")
    plt.xlabel("time")
    plt.ylabel("drop rate")
    plt.legend()
    
    plt.tight_layout()
    print(graph_file_name)
    plt.savefig(graph_file_name, dpi=300)
    
    return


def get_usage_dict(monitor_log):
    usage_dict = {
        "cpu": [],
        "user_cpu": [],
        "sys_cpu": [],
        "memory": [],
        "network_send": [],
        "network_recv": [],
        "recv_drop": [],
        "time_stamp": []
    }
    
    with open(monitor_log, 'r') as file:
        tmp_dict = json.load(file)
    
    usage_dict["time_stamp"] = [item[0] for item in tmp_dict["cpu"]]
    
    for key in tmp_dict.keys():
        if(key != "network" and key != "user_cpu" and key != "sys_cpu"):
            usage_dict[key] = [item[1] for item in tmp_dict[key]]
        else:
            send_list = [item[1][0] for item in tmp_dict["network"]]
            recv_list = [item[1][1] for item in tmp_dict["network"]]
            recv_drop_list = [item[1][6] for item in tmp_dict["network"]]
            time_stamp_list = [item[0] for item in tmp_dict["network"]]
            
            diff_send = np.diff(send_list)
            diff_recv = np.diff(recv_list)
            diff_drop = np.diff(recv_drop_list)
            diff_time = np.diff(time_stamp_list)
            
            send_speed = (diff_send / (diff_time * (2**30))) * 8
            recv_speed = (diff_recv / (diff_time * (2**30))) * 8
            drop_rate = diff_drop / diff_time
            
            usage_dict["network_recv"] = recv_speed.tolist()
            usage_dict["network_send"] = send_speed.tolist()
            usage_dict["recv_drop"] = drop_rate.tolist()
            
            sys_cpu_list = [item[1] for item in tmp_dict["sys_cpu"]]
            user_cpu_list = [item[1] for item in tmp_dict["user_cpu"]]
            time_stamp_list_cpu = [item[0] for item in tmp_dict["sys_cpu"]]
            
            diff_time_cpu = np.diff(time_stamp_list_cpu)
            sys_cpu_list = np.diff(sys_cpu_list)
            user_cpu_list = np.diff(user_cpu_list)
            sys_cpu_rate = np.array(sys_cpu_list) / diff_time_cpu
            user_cpu_rate = np.array(user_cpu_list) / diff_time_cpu
            
            usage_dict["sys_cpu"] = sys_cpu_rate.tolist()
            usage_dict["user_cpu"] = user_cpu_rate.tolist()
    
    return usage_dict


def get_time_stamp(stamp_file):
    time_stamp_dict = {}
    
    if(os.path.exists(stamp_file) == False):
        return time_stamp_dict
    
    with open(stamp_file, "r") as f:
        lines = f.readlines()
        
    for line in lines:
        match = re.match(r'Key = (.+?) start = ([\d.]+) end = ([\d.]+)', line)
        if match:
            key = match.group(1)
            start = float(match.group(2))
            end = float(match.group(3))
            if key not in time_stamp_dict.keys():
                time_stamp_dict[key] = {"start": start, "end": end}
            time_stamp_dict[key]["start"] = min(time_stamp_dict[key]["start"], start)
            time_stamp_dict[key]["end"] = max(time_stamp_dict[key]["end"], end)
        
    return time_stamp_dict


class SystemMonitor:
    
    def __init__(self, interval):
        self.interval = interval
        self.cpu_list = []
        self.network_list = []
        self.memory_list = []
        self.sys_cpu_list = []
        self.user_cpu_list = []
        self.cpu_running = False
        self.network_running = False
        self.memory_running = False
    
    def start_cpu(self):
        self.cpu_running = True
        self.thread_cpu = threading.Thread(target=self.record_cpu)
        self.thread_cpu.start()
    
    def record_cpu(self):
        while self.cpu_running:
            cpu_percent = psutil.cpu_percent()
            time_stamp = time.time()
            self.cpu_list.append((time_stamp, cpu_percent))
            self.sys_cpu_list.append((time_stamp, psutil.cpu_times().system))
            self.user_cpu_list.append((time_stamp, psutil.cpu_times().user))
            
            time.sleep(self.interval)
            
    def stop_cpu(self):
        self.cpu_running = False
        self.thread_cpu.join()
    
    def start_network(self, interface):
        self.network_running = True
        self.thread_network = threading.Thread(target=self.record_network, args=(interface,))
        self.thread_network.start()
    
    def record_network(self, interface):
        while self.network_running:
            network_percent = psutil.net_io_counters(pernic=True).get(interface)
            time_stamp = time.time()
            self.network_list.append((time_stamp, network_percent))
            time.sleep(self.interval)
    
    def stop_network(self):
        self.network_running = False
        self.thread_network.join()
    
    def start_memory(self):
        self.memory_running = True
        self.thread_memory = threading.Thread(target=self.record_memory)    
        self.thread_memory.start()
    
    def record_memory(self):
        while self.memory_running:
            memory_percent = (psutil.virtual_memory().used) / (2**30)
            time_stamp = time.time()
            self.memory_list.append((time_stamp, memory_percent))
            time.sleep(self.interval)
    
    def stop_memory(self):
        self.memory_running = False
        self.thread_memory.join()
        
    def start_all(self, interface):
        self.start_cpu()
        self.start_memory()
        self.start_network(interface)
    
    def output(self, save_file):
        with open(save_file, 'w') as file:
            json.dump({"cpu": self.cpu_list, "network": self.network_list, "memory": self.memory_list, "user_cpu": self.user_cpu_list, "sys_cpu": self.sys_cpu_list}, file)
        # clear the memory.
        self.cpu_list = []
        self.network_list = []
        self.memory_list = []
        self.sys_cpu_list = []
        self.user_cpu_list = []
    
    def stop_and_output(self, save_file):
        self.stop_cpu()
        self.stop_memory()
        self.stop_network()
        self.output(save_file)


def _cli_main():
    parser = argparse.ArgumentParser(description="Summarize monitor JSON network traffic.")
    parser.add_argument(
        "--aggregate-summary",
        metavar="OUTPUT.txt",
        help="Write aggregated summary for the listed monitor JSON files.",
    )
    parser.add_argument(
        "--title",
        default="Network traffic summary",
        help="Title line in the summary text file.",
    )
    parser.add_argument(
        "monitor_logs",
        nargs="+",
        help="One or more monitor JSON files.",
    )
    args = parser.parse_args()

    if not args.aggregate_summary:
        for monitor_log in args.monitor_logs:
            totals = get_network_totals(monitor_log)
            if totals is None:
                print(f"{monitor_log}: no valid network data", file=sys.stderr)
                continue
            print(
                f"{monitor_log}: sent={format_bytes(totals['bytes_sent'])}, "
                f"recv={format_bytes(totals['bytes_recv'])}, "
                f"total={format_bytes(totals['bytes_total'])}"
            )
        return 0

    aggregate = write_aggregate_traffic_summary(
        args.monitor_logs, args.aggregate_summary, title=args.title
    )
    if aggregate is None:
        print("ERROR: no valid monitor data to aggregate.", file=sys.stderr)
        return 1

    print(format_traffic_summary(aggregate, title=args.title), end="")
    return 0


if __name__ == "__main__":
    sys.exit(_cli_main())