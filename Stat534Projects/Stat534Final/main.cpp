#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <string.h>
#include <gsl/gsl_rng.h>

#define TAG_BALL 1
#define TAG_END 2
#define TEAM_A_START 1 // Team A: 1-6
#define TEAM_B_START 7 // Team B: 7-12

#define EVENT_SCORE 1
#define EVENT_OUT 2
#define EVENT_FAIL 3
#define EVENT_GAME_OVER 4

gsl_rng *rng;
const gsl_rng_type *T;

void referee();
void player(int rank);
int getOppositeTeam(int team_id);
void passToOpponent(int team_id, int sender, int last_player);
int get_team_start(int team_id);

int main(int argc, char *argv[])
{
    gsl_rng_env_setup();
    T = gsl_rng_default;
    rng = gsl_rng_alloc(T);

    MPI_Init(&argc, &argv);
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    if (rank == 0)
    {
        referee();
    }
    else
    {
        player(rank);
    }

    MPI_Finalize();
    return 0;
}

void referee()
{
    FILE *log = fopen("log.txt", "w");
    // optional
    if (log == NULL)
    {
        fprintf(stderr, "Error opening log file.\n");
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    int score[2] = {0, 0}; // score[0] for Team A, score[1] for Team B
    int sets[2] = {0, 0};  // sets[0] for Team A, sets[1] for Team B

    fprintf(log, "Referee: Starting match\n");

    int team = gsl_rng_uniform_int(rng, 2);
    int firstplayer = 0;
    if (team == 0)
    {
        fprintf(log, "Referee: Team A starts serving\n");
        firstplayer = TEAM_A_START + gsl_rng_uniform_int(rng, 6);
    }
    else
    {
        fprintf(log, "Referee: Team B starts serving\n");
        firstplayer = TEAM_B_START + gsl_rng_uniform_int(rng, 6);
    }

    int sender = 0;
    int hit_count = 0;
    int last_player = firstplayer;
    int team_id = team;
    int is_serve = 1;

    int msg[5] = {sender, hit_count, last_player, team_id, 1};
    MPI_Send(msg, 5, MPI_INT, firstplayer, TAG_BALL, MPI_COMM_WORLD);

    while (sets[0] < 3 && sets[1] < 3)
    {
        //[0] = event type, [1] = team id of team that scored, [2] = player_rank
        int workresults[3];
        MPI_Status status;
        MPI_Recv(workresults, 3, MPI_INT, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &status);

        int event_type = workresults[0];
        int team_id = workresults[1];
        int player_rank = workresults[2];

        score[team_id]++;
        fprintf(log, "Referee: Team %c scored. Score is now %d:%d\n", 'A' + team_id, score[0], score[1]);

        if (event_type == EVENT_SCORE)
        {
            fprintf(log, "Referee: Player %d from Team %c scored!\n", player_rank, 'A' + team_id);
        }
        else if (event_type == EVENT_OUT)
        {
            fprintf(log, "Referee: Player %d from Team %c hit the ball out\n", player_rank, 'A' + team_id);
            team_id = 1 - team_id; // switch teams
            fprintf(log, "Referee: Team %c now serves\n", 'A' + team_id);
        }
        else if (event_type == EVENT_FAIL)
        {
            fprintf(log, "Referee: Player %d from Team %c failed to hit the ball\n", player_rank, 'A' + team_id);
            team_id = 1 - team_id;
            fprintf(log, "Referee: Team %c now serves\n", 'A' + team_id);
        }
        else if (event_type == EVENT_GAME_OVER)
        {
            fprintf(log, "Referee: Game over. Final score is %d:%d\n", score[0], score[1]);
            for (int i = TEAM_A_START; i < 7; i++)
            {
                MPI_Send(NULL, 0, MPI_INT, i, TAG_END, MPI_COMM_WORLD);
            }
            for (int i = TEAM_B_START; i < 13; i++)
            {
                MPI_Send(NULL, 0, MPI_INT, i, TAG_END, MPI_COMM_WORLD);
            }
            break;
        }

        hit_count = 0;
        last_player = player_rank;
        is_serve = 1;
        sender = 0;

        int nextplayer = 0;
        if (team == 0)
        {
            nextplayer = TEAM_A_START + gsl_rng_uniform_int(rng, 6);
        }
        else
        {
            nextplayer = TEAM_B_START + gsl_rng_uniform_int(rng, 6);
        }

        msg[0] = sender;
        msg[1] = hit_count;
        msg[2] = last_player;
        msg[3] = team_id;
        msg[4] = 1;

        MPI_Send(msg, 5, MPI_INT, nextplayer, TAG_BALL, MPI_COMM_WORLD);

        if (score[team_id] >= 25 && score[team_id] - score[1 - team_id] >= 2)
        {
            sets[team_id]++;
            fprintf(log, "Referee: Team %c wins the set! Sets are now %d:%d\n", 'A' + team_id, sets[0], sets[1]);
            score[0] = 0;
            score[1] = 0;
        }
    }
}

void player(int rank)
{
    int workresults[5] = {0, 0, 0, 0, 0}; // [0] = sender, [1] = hit_count, [2] = last_player, [3] = team_id, [4] = is_serve
    MPI_Status status;
    MPI_Recv(workresults, 5, MPI_INT, MPI_ANY_SOURCE, MPI_ANY_TAG, MPI_COMM_WORLD, &status);

    int sender = workresults[0];
    ;
    int hit_count = workresults[1];
    int team_id = workresults[3];

    if (workresults[4] == 1)
    {
        int decision = gsl_rng_uniform_int(rng, 4);
        int msg[3] = {0, team_id, rank};
        if (decision == 0)
        {
            msg[0] = EVENT_OUT;
            MPI_Send(msg, 3, MPI_INT, 0, TAG_BALL, MPI_COMM_WORLD);
        }
        else if (decision == 1)
        {
            msg[0] = EVENT_SCORE;
            MPI_Send(msg, 3, MPI_INT, 0, TAG_BALL, MPI_COMM_WORLD);
        }
        else
        {
            passToOpponent(team_id, sender, rank);
        }
    }
    else if (workresults[4] == 0)
    {
        int team = gsl_rng_uniform_int(rng, 2);
        if (team == team_id)
        {
            // Player is on the same team
            if (hit_count < 3)
            {
                int teammates[5];
                int id = 0;
                int teamStart = get_team_start(team_id);
                for (int i = teamStart; i < teamStart + 6; i++)
                {
                    if (i != rank)
                    {
                        teammates[id++] = i;
                    }
                }
                int index = gsl_rng_uniform_int(rng, 5);
                int teammate = teammates[index];
                hit_count++;
                int msg[5] = {sender, hit_count, rank, team_id, 0};
                MPI_Send(msg, 5, MPI_INT, teammate, TAG_BALL, MPI_COMM_WORLD);
            }
            else
            {
                // Player has hit the ball 3 times, they have to hit it out or score
                int decision = gsl_rng_uniform_int(rng, 2);
                int msg[3] = {0, team_id, rank};
                if (decision == 0)
                {
                    msg[0] = EVENT_FAIL;
                    MPI_Send(msg, 3, MPI_INT, 0, TAG_BALL, MPI_COMM_WORLD);
                }
                else
                {
                    msg[0] = EVENT_SCORE;
                    MPI_Send(msg, 3, MPI_INT, 0, TAG_BALL, MPI_COMM_WORLD);
                }
            }
        }
    }
}

// Helper methods to organize code
int get_team_start(int team_id)
{
    if (team_id == 0)
    {
        return TEAM_A_START;
    }
    else
    {
        return TEAM_B_START;
    }
}

void passToOpponent(int team_id, int sender, int last_player)
{
    int opposite_team = getOppositeTeam(team_id);
    int opponent = get_team_start(opposite_team) + gsl_rng_uniform_int(rng, 6);
    int msg[5] = {sender, 0, last_player, opposite_team, 0};
    MPI_Send(msg, 5, MPI_INT, opponent, TAG_BALL, MPI_COMM_WORLD);
}

int getOppositeTeam(int team_id)
{
    return 1 - team_id;
}