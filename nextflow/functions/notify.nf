// Push notification through ntfy (https://ntfy.sh): one message when a run ends, successful or not.
// The topic comes from params.ntfy_topic (default: environment variable T2T_NTFY_TOPIC on the machine
// that runs Nextflow). Anyone who knows the topic can read it, so it is kept out of git.
def notifyRunEnd() {
    def topic = params.ntfy_topic
    if (!topic) {
        return
    }
    def ok = workflow.success
    def title = "T2T ${params.mode}: ${ok ? 'finished' : 'FAILED'} (${workflow.runName})"
    def lines = [
        "Duration: ${workflow.duration}",
        "Tasks: ${workflow.stats.succeedCount} ok, ${workflow.stats.cachedCount} cached, ${workflow.stats.failedCount} failed",
        "Launch dir: ${workflow.launchDir}",
    ]
    if (!ok) {
        lines << "Error: ${workflow.errorMessage ?: 'see .nextflow.log'}"
    }
    try {
        def conn = new java.net.URL("${params.ntfy_server}/${topic}").openConnection()
        conn.setRequestMethod('POST')
        conn.setDoOutput(true)
        conn.setRequestProperty('Title', title)
        conn.setRequestProperty('Priority', ok ? 'default' : 'high')
        conn.setRequestProperty('Tags', ok ? 'white_check_mark' : 'rotating_light')
        conn.getOutputStream().withWriter('UTF-8') { w -> w << lines.join('\n') }
        log.info "ntfy notification sent (HTTP ${conn.getResponseCode()})"
    } catch (Exception e) {
        log.warn "ntfy notification failed: ${e.message}"
    }
}
